//! 半速度の通しの復号器（BABA-1 §5.5 誤り推定・§5.6 フレームの繰り返し・§5.7 消音、§7.3 トーン）。
//!
//! 1 フレームの流れ（BABA Flow Chart 9 の順序を半速度の数値で読む）:
//! 1. 式 55・56: ε_T = ε0 + ε1、ε_R(0) = 0.95 ε_R(−1) + 0.001064 ε_T（初期値 ε_R(−1) = 0）。
//! 2. 欄の分解（`frame::unpack`）。
//! 3. 無効の判定（§5.6）: 消失フレーム（b0 = 120..=123、および読めない 126・127）、ε0 ≥ 4（c0 の訂正不能を含む）、
//!    式 57・58（ε0 ≥ 2 かつ ε_T ≥ 6）、規格に無い番号のトーン（§7.3）。
//!    軟判定の誤り訂正の結果（`FecResult::soft`）には既定で閾値を上げた [`RepeatRule::SOFT`]（ε0 ≥ 6、または ε0 ≥ 3 かつ
//!    ε_T ≥ 8）に c1 の条件 ε1 ≥ [`SOFT_C1_LIMIT`]（6）を足して掛ける（規格からの逸脱。下の「規格が定めず本実装で決めたこと」）。
//! 4. 動作の決定（§5.7）: ε_R > .096、または無効が 4 枚続いた（4 回目の繰り返しの代わりに消音）なら消音。
//!    そうでなく無効なら繰り返し、有効なら通常。
//! 5. 通常: 音声は `ParamDecoder::decode_voice`（利得・対数振幅の予測の記憶を更新）、無音は `decode_silence`
//!    （記憶は変えない）→ 強調（BABA §8）→ 適応平滑（BABA §9）→ 合成（BABA §11）。トーンは `ToneSynth`。
//!    繰り返し: 前の有効なフレームで実際に合成したパラメータで合成する（式 59〜64）。振幅 M̄l(−1) は強調と適応平滑の
//!    γ_M を掛けた後（BABA §8 式 108〜110 の下と Flow Chart 9: 繰り返し用の保存は平滑の後）、有声/無声 ṽl(−1)（式 62）も
//!    式 113（平滑の V_M で大きな無声の高調波を有声へ変える）の後の、合成に使った判定（コントローラの裁定）。
//!    強調も平滑も掛け直さない。
//!    消音: 繰り返しと同じパラメータの更新（式 59〜64）をしてから合成を飛ばし、[−5, 5] の一様な雑音を出す（§5.7）。
//!
//! 規格が定めず本実装で決めたこと:
//! - ε_R の消音（§5.7「ε_R > .096 では消音しなければならない」）は無効なフレームにも掛ける
//!   （無効が 3 枚以下の連続でも ε_R > .096 なら繰り返しではなく消音。試験 `error_rate_mutes_invalid_frames_too`）。
//!   BABA Flow Chart 9 は無効なフレームを ε_R の判定より先に繰り返しへ分けるが、流れ図は説明用なので
//!   BABA-1 §5.7 本文の「しなければならない」を優先した。
//! - ε_R で消音した有効なフレームは、§5.7 の推奨（まず式 59〜64 の更新）どおり受信した欄を使わない
//!   （利得・予測の記憶も更新しない）。連続の無効の回数は 0 に戻す（フレーム自体は §5.6 の検査を通っている）。
//! - 伝送路で失われたフレーム（`decode_lost`）は消失フレームと同じに扱い、ε_R は更新しない（受信していないので ε が無い）。
//! - 長い欠落と呼び出し側が分かっているときの入口 `decode_mute` は、繰り返しを挟まず §5.7 の消音へすぐ入る
//!   （連続の無効の回数を 4 以上にする。続く `decode_lost` も消音のまま、有効なフレームで 0 に戻る）。
//! - トーンの番号の有効性は `ToneSynth::synthesize` の 1 回の呼び出しで決める（`None` = 規格に無い番号 = 消失、§7.3）。
//!   有効なトーンを ε_R で消音したフレームでも、トーンの位相はその 1 フレーム分進む。
//! - 「前のフレーム」（繰り返しで写すもの）は最後の有効な音声・無音・トーンのフレーム。前がトーンならトーンを繰り返す
//!   （§5.6 は「前のフレームの復号したパラメータ」とだけ言い、トーンは MBE のパラメータを持たない）。
//!   音声も無音もトーンもまだ無いときは無音フレームの値（振幅 0）を繰り返す。
//! - 合成を飛ばしたフレーム（トーン・消音）のあとは合成器を付属書 A の初期値へ戻す
//!   （古い前フレームの状態を重ね合わせない。次の音声は振幅 0 の前フレームから立ち上がる）。
//! - 快適雑音の乱数は xorshift32（seed は固定）。§5.7 は「[−5, 5] の一様な乱数」とだけ定める。
//! - 適応平滑は通常の音声・無音のフレームだけに掛ける（Flow Chart 9 の (c)）。トーンには掛けない（MBE の振幅が無い）。
//! - 軟判定の誤り訂正（Chase-II、`fec::decode_soft`）の結果には §5.6 の閾値をそのまま掛けず、[`RepeatRule::SOFT`] を掛ける。
//!   §5.6 の閾値は硬判定（訂正能力 3、4 誤りの検出）の ε を前提にしており、軟判定の ε（選んだ符号語と硬判定の距離）は
//!   正しく直した語でも 4〜9 になるので、規格の閾値では正しい語を多く捨てる。BPSK の測定（`examples/halfrate_fec_rules.rs`、
//!   復号器を通した値）で Eb/N0 3dB のとき、規格の閾値は通常（正）79.6%・通常（誤）1.13%・繰り返し 18.6%、
//!   SOFT は 94.0%・2.22%・3.2%（規格どおりの硬判定の経路は 76.5%・7.69%・15.6%）。
//!   硬判定の訂正不能（c0 の 4 誤りの検出）は硬判定の結果にだけ使い、軟判定では規則の ε0 で判定する。
//! - 軟判定の結果には、c1 の整合の条件（ε1 ≥ [`SOFT_C1_LIMIT`] なら無効）も既定で足す。c0 を誤ると m̂1 を外し損ねて
//!   c1 は乱数の語になり符号語から遠くなるので、ε1 は c0 の誤りの見張りになる。T102 の実録音に雑音を足した真値つきの測定
//!   （t102 の `examples/t102_soft_rules.rs`、3 本）では、ε1 ≥ 6 を足すと正しく通る語はほぼ減らずに（−0.1〜−0.3pt）誤って通る語が
//!   0.4〜1.6pt 減る。ε1 ≥ 5 はさらに誤りを減らすが正しい語も 0.5〜1.5pt 捨て、書き起こしの一致が下がったので採らない
//!   （PROVENANCE の第 3 期 T）。合成の BPSK では ε1 の条件は割に合わない（第 2 期 B2）ので、実データで決めた値。
//! - ε_R（式 56）と適応平滑（式 112・115）は、軟判定の結果でも既定で**同じ受信の硬判定の ε**（`FecResult::hard_errors`）で
//!   更新する（[`ErrorRateRule::SOFT`]）。軟判定の距離は硬判定の ε（3〜4 で頭打ち）より大きく出るので、距離で更新すると
//!   規格どおりの硬判定の経路より 1〜2dB 弱い雑音で消音を始め、正しい語まで消す（同じ測定で消音した語の 59〜74% は正しい info。書き起こしも悪くなる）。硬判定の ε で更新すると、消音を始める
//!   信号の強さが規格どおりの硬判定の経路と揃う。
//! - 規格どおりにするなら [`Decoder::standard`]（§5.6 の閾値・c1 の条件なし・ε_R は `errors` で更新）。

use crate::enhance::{Smoother, enhance};
use crate::halfrate::frame::{fields, unpack};
use crate::halfrate::params::ParamDecoder;
use crate::halfrate::{FecResult, HalfRateFrame, ToneFields, fec};
use crate::synth::{Synth, to_pcm};
use crate::tone::ToneSynth;
use crate::types::{FRAME_SAMPLES, MbeParams, ParamKind};

/// 式 56 の ε_R の減衰。
const ER_DECAY: f32 = 0.95;
/// 式 56 の ε_T の係数。
const ER_GAIN: f32 = 0.001064;
/// §5.7: ε_R がこれを超えたら消音。
const ER_MUTE: f32 = 0.096;
/// §5.7: 無効なフレームがこの枚数続いたら（4 回目の繰り返しの代わりに）消音。
const MUTE_AFTER_INVALID: u32 = 4;

/// §5.6 の繰り返しの規則の閾値: ε0 ≥ `e0`、または ε0 ≥ `e0_pair` かつ ε_T ≥ `et_pair` なら無効（繰り返し）。
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct RepeatRule {
    pub e0: u8,
    pub e0_pair: u8,
    pub et_pair: u32,
}

impl RepeatRule {
    /// BABA-1 §5.6 そのまま（ε0 ≥ 4、または式 57・58 の ε0 ≥ 2 かつ ε_T ≥ 6）。硬判定の誤り訂正の既定。
    pub const STANDARD: Self = Self {
        e0: 4,
        e0_pair: 2,
        et_pair: 6,
    };
    /// 軟判定（Chase-II）用（ε0 ≥ 6、または ε0 ≥ 3 かつ ε_T ≥ 8）。規格からの逸脱で、軟判定の誤り訂正の既定。
    /// 軟判定の ε（選んだ符号語と硬判定の距離）は硬判定の訂正能力 3 を超えて出るので、規格の閾値のままでは
    /// 正しく直した語を多く捨てる（BPSK 3dB で正しい語の 17.6%）。閾値は `examples/halfrate_fec_rules.rs` の測定で決めた
    /// （3dB で正しい語の捨て 2.2%・誤って通る語 2.0%。規格の硬判定の経路は 4.4%・8.1%）。根拠は PROVENANCE。
    pub const SOFT: Self = Self {
        e0: 6,
        e0_pair: 3,
        et_pair: 8,
    };

    /// この規則で無効か。
    pub fn rejects(&self, e0: u8, e_t: u32) -> bool {
        e0 >= self.e0 || (e0 >= self.e0_pair && e_t >= self.et_pair)
    }
}
/// 軟判定の結果で ε_R（式 56）と適応平滑（式 112・115）に渡す ε をどちらから取るか。
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ErrorSource {
    /// `FecResult::errors`（軟判定では選んだ符号語と硬判定の距離）
    Errors,
    /// `FecResult::hard_errors`（同じ受信の硬判定を硬判定の誤り訂正に掛けたときの ε。§5.5 の前提の ε）
    HardErrors,
}

/// 軟判定の結果に掛ける ε_R の規則: 式 56 を更新する ε の出どころと、§5.7 の消音の閾値。
/// 硬判定の結果には常に規格どおり（`errors`・.096）を掛ける。
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ErrorRateRule {
    pub source: ErrorSource,
    /// ε_R がこれを超えたら消音（§5.7 は .096）
    pub mute: f32,
}

impl ErrorRateRule {
    /// 規格の式どおり（ε_R を `errors` で更新し、.096 で消音）。軟判定の結果では ε が距離になる。
    pub const STANDARD: Self = Self {
        source: ErrorSource::Errors,
        mute: ER_MUTE,
    };
    /// 軟判定の結果の既定: ε_R を同じ受信の硬判定の ε（`hard_errors`）で更新し、.096 で消音（規格からの逸脱。根拠は PROVENANCE）。
    pub const SOFT: Self = Self {
        source: ErrorSource::HardErrors,
        mute: ER_MUTE,
    };
}

/// 軟判定の結果の c1 の条件の既定: ε1 がこれ以上なら無効（規格からの逸脱。根拠は PROVENANCE の第 3 期 T）。
pub const SOFT_C1_LIMIT: u8 = 6;

/// §5.7 の快適雑音の振幅（[−5, 5] の一様分布）。
const COMFORT_NOISE: f32 = 5.0;
/// 快適雑音の乱数の seed（本実装の選択）。
const NOISE_SEED: u32 = 0x2545_f491;

/// フレームの扱い。
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum FrameAction {
    /// 受信したフレームをそのまま使った
    Normal,
    /// §5.6 のフレームの繰り返し
    Repeat,
    /// §5.7 の消音
    Mute,
}

/// 1 フレームの復号結果。
#[derive(Clone, Debug)]
pub struct Output {
    pub pcm: [i16; FRAME_SAMPLES],
    /// 受信したフレームの種類（失われたフレームは `Erasure`）
    pub frame: HalfRateFrame,
    /// 合成に使った値（強調・平滑の後）。トーンでは無音フレームの値に `ParamKind::Tone` を付けたもの、
    /// 消音では式 59〜64 で更新した（合成には使っていない）値。
    pub params: MbeParams,
    pub action: FrameAction,
    /// 誤り率の推定 ε_R（式 56）
    pub e_r: f32,
}

/// 繰り返しで写す「前のフレーム」。
// 復号器に 1 つだけ持つ値なので、大きい方の変種を箱に入れない。
#[allow(clippy::large_enum_variant)]
#[derive(Clone, Debug)]
enum Last {
    /// 音声・無音で合成に使ったパラメータ（M̄l は強調・平滑の後、有声/無声は式 113 の後＝合成に使った判定）
    Mbe(MbeParams),
    Tone(ToneFields),
}

/// 半速度の復号器。
#[derive(Clone, Debug)]
pub struct Decoder {
    /// ε_R(−1)
    e_r: f32,
    /// 連続した無効フレームの枚数
    invalid_run: u32,
    params: ParamDecoder,
    smoother: Smoother,
    synth: Synth,
    tone: ToneSynth,
    last: Last,
    noise: u32,
    /// 硬判定（`FecResult::soft == false`）の結果に掛ける §5.6 の規則
    hard_rule: RepeatRule,
    /// 軟判定（`FecResult::soft == true`）の結果に掛ける §5.6 の規則
    soft_rule: RepeatRule,
    /// 軟判定の結果に掛ける ε_R の規則
    soft_error_rate: ErrorRateRule,
    /// 軟判定の結果で、c1 の ε1 がこれ以上なら無効（`None` で掛けない）
    soft_c1_limit: Option<u8>,
    /// 直近の受信フレームで使った消音の閾値（失われたフレームはこれを引き継ぐ）
    mute_threshold: f32,
}

impl Default for Decoder {
    fn default() -> Self {
        Self::new()
    }
}

impl Decoder {
    pub fn new() -> Self {
        Self {
            e_r: 0.0,
            invalid_run: 0,
            params: ParamDecoder::new(),
            smoother: Smoother::new(),
            synth: Synth::new(),
            tone: ToneSynth::new(),
            last: Last::Mbe(MbeParams::silence()),
            noise: NOISE_SEED,
            hard_rule: RepeatRule::STANDARD,
            soft_rule: RepeatRule::SOFT,
            soft_error_rate: ErrorRateRule::SOFT,
            soft_c1_limit: Some(SOFT_C1_LIMIT),
            mute_threshold: ER_MUTE,
        }
    }

    /// 規格どおりの復号器（軟判定の結果にも §5.6 の閾値を掛け、c1 の条件は掛けず、ε_R は `errors` で更新する）。
    pub fn standard() -> Self {
        Self::with_rules(RepeatRule::STANDARD, RepeatRule::STANDARD)
            .with_error_rate(ErrorRateRule::STANDARD)
            .with_soft_c1_limit(None)
    }

    /// 繰り返しの規則を指定して作る（ε_R の規則と c1 の条件は既定のまま。全部を規格どおりにするなら [`standard`](Self::standard)）。
    pub fn with_rules(hard: RepeatRule, soft: RepeatRule) -> Self {
        Self {
            hard_rule: hard,
            soft_rule: soft,
            ..Self::new()
        }
    }

    /// 軟判定の結果に掛ける ε_R の規則を変える（既定 [`ErrorRateRule::SOFT`]）。
    pub fn with_error_rate(mut self, rule: ErrorRateRule) -> Self {
        self.soft_error_rate = rule;
        self
    }

    /// 軟判定の結果に足す c1 の条件（ε1 ≥ `limit` なら無効）を変える。`None` で掛けない（既定 `Some(SOFT_C1_LIMIT)`）。
    pub fn with_soft_c1_limit(mut self, limit: Option<u8>) -> Self {
        self.soft_c1_limit = limit;
        self
    }

    /// 初期状態へ戻す（規則は保つ）。
    pub fn reset(&mut self) {
        *self = Self::with_rules(self.hard_rule, self.soft_rule)
            .with_error_rate(self.soft_error_rate)
            .with_soft_c1_limit(self.soft_c1_limit);
    }

    /// 軟判定の符号ベクトルから復号する（`fec::decode_soft` → [`decode`](Self::decode)）。
    pub fn decode_soft_vectors(&mut self, s: &fec::SoftVectors) -> Output {
        self.decode(&fec::decode_soft(s))
    }

    /// 符号ベクトル c0..c3 から復号する（`fec::decode` → [`decode`](Self::decode)）。
    pub fn decode_vectors(&mut self, c: [u32; 4]) -> Output {
        self.decode(&fec::decode(c))
    }

    /// 誤り訂正の後の結果から 1 フレームを復号する。秘話などで `info` を書き換えたあとの値を渡してよい。
    pub fn decode(&mut self, fec: &FecResult) -> Output {
        // 式 55・56（軟判定の結果では ε_R と平滑に渡す ε を規則で選ぶ。繰り返しの規則は常に `errors`）
        let e_t = fec.error_total();
        let e_t_rate = if fec.soft {
            self.mute_threshold = self.soft_error_rate.mute;
            match self.soft_error_rate.source {
                ErrorSource::Errors => e_t,
                ErrorSource::HardErrors => fec.hard_error_total(),
            }
        } else {
            self.mute_threshold = ER_MUTE;
            e_t
        };
        self.e_r = ER_DECAY * self.e_r + ER_GAIN * e_t_rate as f32;

        let frame = unpack(fec.info);
        // 硬判定では c0 の訂正不能（4 誤りの検出 = ε0 4）も無効。軟判定の訂正不能（距離 ≥ 4）は規則の ε0 で判定し直す。
        let fec_bad = if fec.soft {
            self.soft_rule.rejects(fec.errors[0], e_t)
                || self.soft_c1_limit.is_some_and(|k| fec.errors[1] >= k)
        } else {
            fec.c0_uncorrectable || self.hard_rule.rejects(fec.errors[0], e_t)
        };
        // トーンは合成を 1 回だけ呼んで有効性も決める（§7.3: 規格に無い番号 = None = 消失。255 は無振幅の有効なトーン）
        let mut tone_pcm = None;
        let invalid = fec_bad
            || match frame {
                HalfRateFrame::Erasure => true,
                HalfRateFrame::Tone(t) => {
                    tone_pcm = self.tone.synthesize(&t);
                    tone_pcm.is_none()
                }
                _ => false,
            };
        self.finish(frame, fec.info, invalid, e_t_rate, tone_pcm)
    }

    /// 伝送路で失われたフレーム（消失フレームと同じ扱い。ε_R は変えない）。
    pub fn decode_lost(&mut self) -> Output {
        self.finish(HalfRateFrame::Erasure, [0; 4], true, 0, None)
    }

    /// 失われたフレームを、繰り返しを挟まずすぐに消音する（呼び出し側が長い欠落と分かっているとき。例: t102 の
    /// `MAX_LOST_RUN` を超える欠落）。§5.7 の消音と同じく式 59〜64 の更新をして合成を飛ばし、[−5, 5] の快適雑音を出す
    /// （合成器は付属書 A の初期値へ戻す）。ε_R は変えない（[`decode_lost`](Self::decode_lost) と同じ、受信していないので ε が無い）。
    ///
    /// 連続の無効の回数は少なくとも 4（消音へ入る回数）にする ⟹ 続けて [`decode_lost`](Self::decode_lost) を呼んでも
    /// 繰り返しへ戻らず消音のまま。有効なフレームが来れば回数は 0 に戻り、そのフレームから通常の合成になる
    /// （合成器は初期値から立ち上がる）。規格には無い入口で、本実装の選択（§5.7 の消音を 4 枚目より前に始めるだけ）。
    pub fn decode_mute(&mut self) -> Output {
        self.invalid_run = self.invalid_run.saturating_add(1).max(MUTE_AFTER_INVALID);
        let (pcm, params) = self.mute();
        Output {
            pcm,
            frame: HalfRateFrame::Erasure,
            params,
            action: FrameAction::Mute,
            e_r: self.e_r,
        }
    }

    fn finish(
        &mut self,
        frame: HalfRateFrame,
        info: [u16; 4],
        invalid: bool,
        e_t: u32,
        tone_pcm: Option<[f32; FRAME_SAMPLES]>,
    ) -> Output {
        if invalid {
            self.invalid_run = self.invalid_run.saturating_add(1);
        } else {
            self.invalid_run = 0;
        }
        let action = if self.e_r > self.mute_threshold || self.invalid_run >= MUTE_AFTER_INVALID {
            FrameAction::Mute
        } else if invalid {
            FrameAction::Repeat
        } else {
            FrameAction::Normal
        };

        let (pcm, params) = match action {
            FrameAction::Normal => self.normal(&frame, info, e_t, tone_pcm),
            FrameAction::Repeat => self.repeat(),
            FrameAction::Mute => self.mute(),
        };
        Output {
            pcm,
            frame,
            params,
            action,
            e_r: self.e_r,
        }
    }

    /// 有効なフレーム（音声・無音・トーン）。
    fn normal(
        &mut self,
        frame: &HalfRateFrame,
        info: [u16; 4],
        e_t: u32,
        tone_pcm: Option<[f32; FRAME_SAMPLES]>,
    ) -> ([i16; FRAME_SAMPLES], MbeParams) {
        let raw = match frame {
            HalfRateFrame::Voice(v) => self.params.decode_voice(v),
            HalfRateFrame::Silence => self.params.decode_silence(&fields(info)),
            HalfRateFrame::Tone(t) => {
                // 有効なトーンは `decode` で合成済み（無効なら Normal にならない）
                let x = tone_pcm.expect("有効なトーンは合成済み");
                self.last = Last::Tone(*t);
                self.synth.reset();
                return (to_pcm(&x), tone_params(t));
            }
            // 消失は `decode` で無効にしてあるのでここへは来ない
            HalfRateFrame::Erasure => unreachable!("消失フレームは無効"),
        };
        let mut p = raw;
        enhance(&mut p);
        self.smoother.apply(&mut p, self.e_r, e_t);
        let pcm = to_pcm(&self.synth.synthesize(&p));
        // 式 62〜64 の ṽl(−1)・M̄l(−1) は合成に使った値（有声/無声は式 113 の後、振幅は強調と γ_M の後）
        self.last = Last::Mbe(p.clone());
        (pcm, p)
    }

    /// §5.6 の繰り返し（式 59〜64）。保存した M̄l(−1)・ṽl(−1) をそのまま合成する（強調・平滑は掛けない）。
    fn repeat(&mut self) -> ([i16; FRAME_SAMPLES], MbeParams) {
        match self.last.clone() {
            Last::Mbe(p) => {
                let pcm = to_pcm(&self.synth.synthesize(&p));
                (pcm, p)
            }
            Last::Tone(t) => {
                // `Last::Tone` は合成できたトーンだけを保存している
                let x = self.tone.synthesize(&t).expect("保存したトーンは有効");
                self.synth.reset();
                (to_pcm(&x), tone_params(&t))
            }
        }
    }

    /// §5.7 の消音: 式 59〜64 の更新をして合成を飛ばし、[−5, 5] の一様な雑音を出す。
    fn mute(&mut self) -> ([i16; FRAME_SAMPLES], MbeParams) {
        let params = match &self.last {
            Last::Mbe(p) => p.clone(),
            Last::Tone(t) => tone_params(t),
        };
        self.synth.reset();
        let mut x = [0.0f32; FRAME_SAMPLES];
        for v in x.iter_mut() {
            *v = COMFORT_NOISE * (2.0 * self.next_uniform() - 1.0);
        }
        (to_pcm(&x), params)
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

/// トーンのフレームの `Output::params`（無音フレームの値に種類だけ付ける）。
fn tone_params(t: &ToneFields) -> MbeParams {
    let mut p = MbeParams::silence();
    p.kind = ParamKind::Tone {
        index: t.index,
        amplitude: t.amplitude,
    };
    p
}
