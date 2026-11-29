//! 全速度の通しの復号器（BABA §7.6 誤り推定・§7.7 フレームの繰り返し・§7.8 消音、§8 強調・§9 適応平滑・§11 合成）。
//!
//! 1 フレームの流れ（BABA 付属書 K の Flow Chart 9 の順序）:
//! 1. 式 95・96: ε_T = ε0 + … + ε6、ε_R(0) = 0.95 ε_R(−1) + 0.000365 ε_T（初期値 ε_R(−1) = 0、付属書 A）。
//! 2. 欄の分解（`frame::unpack`）。
//! 3. 無効の判定（§7.7、印刷 46 ページ）: b̃0 が 208..=255、または式 97・98（ε0 ≥ 2 かつ ε_T ≥ 10 + 40 ε_R）。
//!    式 98 の ε_R は手順 1 で更新した ε_R(0) と読む（§7.6 が ε_R(0) を「今のフレームの誤り率の推定」と呼ぶ）。
//! 4. 動作の決定（§7.8）: ε_R > .0875 なら消音。そうでなく無効なら繰り返し、有効なら通常。
//! 5. 通常: `ParamDecoder::decode_voice`（予測の記憶を更新）→ 強調（§8）→ 適応平滑（§9）→ 合成（§11）。
//!    繰り返し（式 99〜104）: 前の有効なフレームで合成に使ったパラメータ（M̄l は強調と γ_M の後、有声/無声は式 113 の後）を
//!    そのまま合成する。予測の記憶（M̃l、L̃）は変えない（式 100・103）。強調も平滑も掛け直さない（Flow Chart 9）。
//!    消音: 繰り返しと同じ更新をしてから合成を飛ばし、[−5, 5] の一様な雑音を出す（§7.8 の推奨）。
//!
//! 規格が定めず本実装で決めたこと（半速度の `halfrate::decoder` と揃えた）:
//! - 無効なフレームが 4 枚続いたら（4 回目の繰り返しの代わりに）消音する。BABA §7.7・7.8 には無い規則で、
//!   BABA-1 §5.7 の半速度の規則を借りた（mbelib も繰り返しが 3 回を超えると無音にする。伝送路で失われたフレームが続いたとき
//!   いつまでも同じ音を鳴らさないため）。`Decoder::with_rules` の `mute_after` で変えられる（`u32::MAX` で規格どおり）。
//! - ε_R の消音は無効なフレームにも掛ける（§7.8「ε_R > .0875 では消音しなければならない」）。
//! - ε_R で消音した有効なフレームは受信した欄を使わない（予測の記憶も更新しない）。
//! - 伝送路で失われたフレーム（`decode_lost`）は b̃0 が無効なフレームと同じに扱い、ε_R は更新しない。
//! - 合成を飛ばしたフレーム（消音）のあとは合成器を付属書 A の初期値へ戻す。
//! - 快適雑音の乱数は xorshift32（seed は固定）。
//! - 適応平滑（式 112）の ε4: û4 の Hamming の訂正数を `Smoother::apply_with_e4` で中段の条件へ渡す。
//! - 軟判定の誤り訂正の結果（`FecResult::soft`）には別の規則（[`RepeatRule::SOFT`]）を掛けられる。軟判定の ε は
//!   選んだ符号語と硬判定の距離で、硬判定の訂正能力を超えて出るため（測定と既定値は [`RepeatRule::SOFT`] の doc）。

use super::frame::unpack;
use super::params::{INITIAL_L, ParamDecoder};
use super::{FRAME_BITS, FecResult, ImbeFrame, fec};
use crate::enhance::{Smoother, enhance};
use crate::synth::{Synth, to_pcm};
use crate::types::{FRAME_SAMPLES, MAX_L, MbeParams, ParamKind};

/// 式 96 の ε_R の減衰。
const ER_DECAY: f32 = 0.95;
/// 式 96 の ε_T の係数。
const ER_GAIN: f32 = 0.000365;
/// §7.8: ε_R がこれを超えたら消音。
const ER_MUTE: f32 = 0.0875;
/// 無効なフレームがこの枚数続いたら消音（本実装の選択。BABA-1 §5.7 の半速度の規則と同じ値）。
pub const MUTE_AFTER_INVALID: u32 = 4;
/// §7.8 の快適雑音の振幅（[−5, 5] の一様分布）。
const COMFORT_NOISE: f32 = 5.0;
/// 快適雑音の乱数の seed（本実装の選択）。
const NOISE_SEED: u32 = 0x2545_f491;

/// §7.7 の繰り返しの規則: ε0 ≥ `e0` かつ ε_T ≥ `et_base` + `et_slope` ε_R なら無効。
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct RepeatRule {
    pub e0: u8,
    pub et_base: f32,
    pub et_slope: f32,
}

impl RepeatRule {
    /// BABA §7.7 式 97・98 そのまま（ε0 ≥ 2 かつ ε_T ≥ 10 + 40 ε_R）。
    pub const STANDARD: Self = Self {
        e0: 2,
        et_base: 10.0,
        et_slope: 40.0,
    };
    /// 軟判定（Golay は Chase-II、Hamming は最尤）用（ε0 ≥ 3 かつ ε_T ≥ 14 + 40 ε_R）。規格からの逸脱で、軟判定の結果の既定。
    /// 軟判定の ε は硬判定より大きく出るので、規格の閾値では正しく直したフレームを捨てる。BPSK の測定
    /// （`examples/imbe_fec_rules.rs`、20000 フレーム、「正しい」= û0..û3 が一致）で Eb/N0 3dB のとき:
    /// 軟判定 + 規格の閾値は 通常（正）95.4%・通常（誤）0.95%・繰り返し 3.7%、軟判定 + SOFT は 98.4%・1.19%・0.4%
    /// （規格どおりの硬判定の経路は 83.4%・11.98%・4.6%）。2dB では 78.7%・4.74%・15.1% 対 89.3%・6.82%・2.4%（硬 60.2%・25.44%・14.4%）。
    /// 規格どおりにするなら `Decoder::with_rules(RepeatRule::STANDARD, RepeatRule::STANDARD, ..)`。
    pub const SOFT: Self = Self {
        e0: 3,
        et_base: 14.0,
        et_slope: 40.0,
    };

    /// この規則で無効か。
    pub fn rejects(&self, e0: u8, e_t: u32, e_r: f32) -> bool {
        e0 >= self.e0 && e_t as f32 >= self.et_base + self.et_slope * e_r
    }
}

/// フレームの扱い。
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum FrameAction {
    /// 受信したフレームをそのまま使った
    Normal,
    /// §7.7 のフレームの繰り返し
    Repeat,
    /// §7.8 の消音
    Mute,
}

/// 1 フレームの復号結果。
#[derive(Clone, Debug)]
pub struct Output {
    pub pcm: [i16; FRAME_SAMPLES],
    /// 受信したフレームの欄（失われたフレームは `Lost`）
    pub frame: ImbeFrame,
    /// 合成に使った値（強調・平滑の後）。消音では式 99〜104 で更新した（合成には使っていない）値。
    pub params: MbeParams,
    pub action: FrameAction,
    /// 誤り率の推定 ε_R（式 96）
    pub e_r: f32,
    /// ε_T（式 95。失われたフレームでは 0）
    pub e_t: u32,
}

/// 付属書 A の前フレームの値（ω̃0(−1) = .02985π、L̃(−1) = 30、v̄l(−1) = 0、M̄l(−1) = 0）。
/// 繰り返し・消音で写す「前のフレーム」の初期値。`log2_m` は予測の記憶の初期値 0（M̃l(−1) = 1）。
pub fn initial_params() -> MbeParams {
    MbeParams {
        kind: ParamKind::Silence,
        w0: 0.02985 * core::f32::consts::PI,
        l: INITIAL_L,
        voiced: [false; MAX_L + 1],
        log2_m: [0.0; MAX_L + 1],
        m: [0.0; MAX_L + 1],
        gamma: 0.0,
    }
}

/// 全速度の復号器。
#[derive(Clone, Debug)]
pub struct Decoder {
    /// ε_R(−1)
    e_r: f32,
    /// 連続した無効フレームの枚数
    invalid_run: u32,
    params: ParamDecoder,
    smoother: Smoother,
    synth: Synth,
    /// 前の有効なフレームで合成に使ったパラメータ
    last: MbeParams,
    noise: u32,
    hard_rule: RepeatRule,
    soft_rule: RepeatRule,
    mute_after: u32,
}

impl Default for Decoder {
    fn default() -> Self {
        Self::new()
    }
}

impl Decoder {
    pub fn new() -> Self {
        Self::with_rules(RepeatRule::STANDARD, RepeatRule::SOFT, MUTE_AFTER_INVALID)
    }

    /// 繰り返しの規則と、連続の無効で消音するまでの枚数を指定して作る。
    /// 規格どおりにするなら `with_rules(RepeatRule::STANDARD, RepeatRule::STANDARD, u32::MAX)`。
    pub fn with_rules(hard: RepeatRule, soft: RepeatRule, mute_after: u32) -> Self {
        Self {
            e_r: 0.0,
            invalid_run: 0,
            params: ParamDecoder::new(),
            smoother: Smoother::new(),
            synth: Synth::new(),
            last: initial_params(),
            noise: NOISE_SEED,
            hard_rule: hard,
            soft_rule: soft,
            mute_after,
        }
    }

    /// 初期状態へ戻す（規則は保つ）。
    pub fn reset(&mut self) {
        *self = Self::with_rules(self.hard_rule, self.soft_rule, self.mute_after);
    }

    /// 予測の記憶（解析用）。
    pub fn param_decoder(&self) -> &ParamDecoder {
        &self.params
    }

    /// 送る順の 144 ビット（硬判定、各要素の最下位ビット）から復号する。
    pub fn decode_bits(&mut self, bits: &[u8; FRAME_BITS]) -> Output {
        self.decode(&fec::decode_frame(bits))
    }

    /// 72 ダイビット（各要素 0..=3、ビット 1 が先）から復号する。
    pub fn decode_dibits(&mut self, dibits: &[u8; 72]) -> Output {
        self.decode_bits(&fec::dibits_to_bits(dibits))
    }

    /// 送る順の 144 個の LLR（正なら 1 らしい）から軟判定で復号する。
    pub fn decode_soft(&mut self, llr: &[f32; FRAME_BITS]) -> Output {
        self.decode(&fec::decode_frame_soft(llr))
    }

    /// 符号ベクトル c̃0..c̃7（インタリーブを外した後）から復号する。
    pub fn decode_vectors(&mut self, c: [u32; 8]) -> Output {
        self.decode(&fec::decode(c))
    }

    /// 軟判定の符号ベクトルから復号する。
    pub fn decode_soft_vectors(&mut self, s: &fec::SoftVectors) -> Output {
        self.decode(&fec::decode_soft(s))
    }

    /// 誤り訂正の後の結果から 1 フレームを復号する。暗号を外したあとの `info` を渡してよい（§7.2）。
    pub fn decode(&mut self, fec: &FecResult) -> Output {
        // 式 95・96
        let e_t = fec.error_total();
        self.e_r = ER_DECAY * self.e_r + ER_GAIN * e_t as f32;
        let frame = unpack(fec.info);
        let rule = if fec.soft {
            self.soft_rule
        } else {
            self.hard_rule
        };
        let invalid = matches!(frame, ImbeFrame::Invalid { .. })
            || rule.rejects(fec.errors[0], e_t, self.e_r);
        self.finish(frame, invalid, e_t, u32::from(fec.errors[4]))
    }

    /// 伝送路で失われたフレーム（無効なフレームと同じ扱い。ε_R は変えない）。
    pub fn decode_lost(&mut self) -> Output {
        self.finish(ImbeFrame::Lost, true, 0, 0)
    }

    fn finish(&mut self, frame: ImbeFrame, invalid: bool, e_t: u32, e4: u32) -> Output {
        if invalid {
            self.invalid_run = self.invalid_run.saturating_add(1);
        } else {
            self.invalid_run = 0;
        }
        let action = if self.e_r > ER_MUTE || self.invalid_run >= self.mute_after {
            FrameAction::Mute
        } else if invalid {
            FrameAction::Repeat
        } else {
            FrameAction::Normal
        };
        let (pcm, params) = match (action, &frame) {
            (FrameAction::Normal, ImbeFrame::Voice(v)) => {
                let mut p = self.params.decode_voice(v);
                enhance(&mut p);
                self.smoother.apply_with_e4(&mut p, self.e_r, e_t, e4);
                let pcm = to_pcm(&self.synth.synthesize(&p));
                self.last = p.clone();
                (pcm, p)
            }
            (FrameAction::Normal, _) => unreachable!("音声でないフレームは無効"),
            (FrameAction::Repeat, _) => {
                let p = self.last.clone();
                (to_pcm(&self.synth.synthesize(&p)), p)
            }
            (FrameAction::Mute, _) => {
                self.synth.reset();
                let mut x = [0.0f32; FRAME_SAMPLES];
                for v in x.iter_mut() {
                    *v = COMFORT_NOISE * (2.0 * self.next_uniform() - 1.0);
                }
                (to_pcm(&x), self.last.clone())
            }
        };
        Output {
            pcm,
            frame,
            params,
            action,
            e_r: self.e_r,
            e_t,
        }
    }

    /// [0, 1] の一様な乱数（xorshift32）。
    fn next_uniform(&mut self) -> f32 {
        let mut s = self.noise;
        s ^= s << 13;
        s ^= s >> 17;
        s ^= s << 5;
        self.noise = s;
        s as f32 / u32::MAX as f32
    }
}
