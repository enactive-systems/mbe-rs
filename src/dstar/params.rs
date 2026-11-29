//! AMBE 3600x2400（D-STAR）の欄 → MBE パラメータ。
//!
//! # 出自と読み（PROVENANCE 第 2 期 課題 D に測定値つきで記録）
//! - ピッチ（[`PitchLaw`]）: 既定は実チップ（DVSI AMBE-3000、D-STAR の 2400 bps）を外から測った則
//!   f0 = 2^(−4.24734 − 0.021762·(b0 + 0.5)) [周期/サンプル]（greyfoxsolid/vocoder の `NOTICE.md` の測定値。コードは読んでいない）。
//!   ambe2-c の `ambeplus.c` の則 f0 = 2^(−4.258322 − 0.021770·b0)（AMBE-3000R で測った値）との差は b0 = 0〜119 で最大 1.3 セント。
//!   mbelib の「推測」の則 2^(−4.311767578125 − 0.021336·(b0 + 0.5)) はチップより 2〜6% 高い（greyfox の測定）ので選ばない。
//! - 高調波の本数（[`LRule`]）: 既定は実チップで測った L = max(9, ⌊0.46288/f0⌋)（同じく `NOTICE.md`。全 120 コードで
//!   チップの測定 `dstar_chip_harmonics.txt` と一致することを `tests/dstar_vs_chip.rs` で確かめる）。上限は 56。
//!   mbelib の `AmbePlusLtable` は 120 コード中 102 で 1〜4 本多い（`tables::dstar::L_TABLE_MBELIB`、比べるために持つ）。
//! - 有声/無声: b1 → mbelib の `AmbePlusVuv[b1]`（8 帯域、ambe2-c の `AP_VOICING` と一致）、高調波 l の帯は ⌊16 l f0⌋
//!   （BABA-1 式 5 の帯の割り当て。0.46288 < 0.5 なので帯は 0..=7）。背景雑音（b0 = 124）は全高調波を無声にする。
//! - 利得（[`GainMode`]）: 既定は**絶対値** γ = AP_GAIN64[b2]/2048（ambe2-c の `ambeplus_tables.c` の AMBE-3000R で測った表、
//!   予測なし。`ambeplus.c` の注記「the AMBE+ gain is absolute」）。根拠（PROVENANCE 第 2 期 課題 D「利得」）: 実チップが復号した
//!   フレームごとの音量（`dstar_en_US_chip_level_db.txt`、2970 枚）と本実装の音量を比べると、絶対値はラグ 0 で相関 0.991・
//!   差の標準偏差 1.58dB、mbelib の差分 γ = Dg[b2] + 0.5 γ(−1)（Dg = `AmbePlusDg`）は 0.892・5.45dB（最良のラグ −1 でも 0.949・3.63dB）。
//!   ⚠設計 §5 の「チップは差分で読む」（2026-11-21、利得の表だけを音量へ逆畳み込みした判定）は**撤回**: 予測係数 0.8 で前の
//!   フレームのスペクトルの形が持ち越され、その分の音量が利得の遅れの効きに見えていた（同じ逆畳み込みを本実装の欄で
//!   やり直すと同じ形 1, 0.66, 0.36 が出るが、復号器全体では絶対値の方がフレームごとに合う）。差分の 2 通りは比べるために残す。
//! - 対数振幅: BABA-1 §4.4（式 27〜45）の手順を、mbelib の AMBE+ の表（PRBA24・PRBA58・HOC b5..b8・ブロック長
//!   `AmbePlusLmprbl`）と予測係数 0.8（実チップの測定。ambe2-c の `AP_RHO` も 0.8、mbelib は 0.65）で。`halfrate::params` と同じ関数。
//!   b8 は 3 ビットで、表の番号は b8·2（上位 3 ビット。mbelib・ambe2-c と同じ）。
//! - 線形振幅: BABA-1 式 46 の形。無声の係数 0.2046/√ω0 に [`ParamConfig::unvoiced_scale`] を掛ける（既定値の根拠はその doc）。
//! - 2000 bps（[`Rate::R2000`]）: `ambeplus.c` の `L2000` の `half_step`: ピッチは b0 + 0.5 の値、利得は表の 2 つの番号
//!   b2 & !1 と b2 | 1 の値の平均（ambe2-c と同じく表の値で平均する。差分の読みでは 2 つの値の平均を Δγ にする）。
//!   ベクトルの欄は落とした LSB = 0 のまま（偶数の番号）。
//! - 予測の記憶の初期値は半速度と同じ Λ̃l(−1) = 1・L̃(−1) = 15・γ(−1) = 0（D-STAR の初期値は不明）。

use crate::halfrate::params::{linear_amplitudes_scaled, predict_log_amplitudes, residuals_from};
use crate::tables::ambeplus::{AP_GAIN64, LMPRBL, PRBA24, PRBA58};
use crate::tables::dstar::{DG, HOC_B5, HOC_B6, HOC_B7, HOC_B8, L_TABLE_MBELIB, VUV};
use crate::types::{MAX_L, MbeParams, ParamKind};

use super::frame::{Fields, Rate};

const TAU: f32 = 2.0 * core::f32::consts::PI;
/// 対数振幅の予測係数（実チップの測定、`AP_RHO`）。
pub const PREDICTION: f32 = 0.8;
/// 予測の記憶の初期値（BABA-1 式 45 の下と同じ）。
const INITIAL_LAMBDA: f32 = 1.0;
const INITIAL_L: usize = 15;
/// Q11 の表（AP_GAIN64）→ log2。
const Q11: f32 = 1.0 / 2048.0;

/// ピッチの則。
#[derive(Clone, Copy, Debug, PartialEq, Eq, Default)]
pub enum PitchLaw {
    /// 実チップ（DVSI AMBE-3000）の測定: f0 = 2^(−4.24734 − 0.021762·(b0 + 0.5))
    #[default]
    Chip,
    /// ambe2-c の `ambeplus.c`（AMBE-3000R の測定）: f0 = 2^(−4.258322 − 0.021770·b0)
    AmbePlus,
}

/// 高調波の本数の決め方。
#[derive(Clone, Copy, Debug, PartialEq, Eq, Default)]
pub enum LRule {
    /// 実チップの測定: L = max(9, ⌊0.46288/f0⌋)（上限 56）
    #[default]
    Chip,
    /// mbelib の `AmbePlusLtable[b0]`（比べるため）
    Mbelib,
}

/// 利得 b2 の読み方。
#[derive(Clone, Copy, Debug, PartialEq, Eq, Default)]
pub enum GainMode {
    /// γ = AP_GAIN64[b2]/2048（ambe2-c の読み。予測なし。既定 = 実チップの音量に合う方）
    #[default]
    Absolute,
    /// γ = Dg[b2] + 0.5 γ(−1)、Dg = mbelib の `AmbePlusDg`（mbelib の読み）
    Differential,
    /// γ = AP_GAIN64[b2]/4096 + 0.5 γ(−1)（ambe2-c の表を半分にして差分で読む）
    DifferentialApGain,
}

/// パラメータの復号の設定。
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ParamConfig {
    pub rate: Rate,
    pub pitch: PitchLaw,
    pub l_rule: LRule,
    pub gain: GainMode,
    /// 無声の高調波の係数（BABA-1 式 46 の 0.2046/√ω0 に掛ける倍率）。
    ///
    /// 既定は [`UNVOICED_SCALE`]。
    pub unvoiced_scale: f32,
}

/// 無声の高調波の係数の既定（BABA-1 式 46 の係数に掛ける倍率）。
///
/// 決め方（PROVENANCE 第 2 期 課題 D「無声の大きさ」）: 実チップが復号したフレームごとの音量（`dstar_en_US_chip_level_db.txt`）と
/// 本実装の音量の差を、フレームの有声の高調波の割合へ回帰した傾き（全無声と全有声の差）から決める。
pub const UNVOICED_SCALE: f32 = 1.0;

impl Default for ParamConfig {
    fn default() -> Self {
        Self {
            rate: Rate::R2400,
            pitch: PitchLaw::Chip,
            l_rule: LRule::Chip,
            gain: GainMode::Absolute,
            unvoiced_scale: UNVOICED_SCALE,
        }
    }
}

/// ピッチ b0（とその則・速度）→ f0 [周期/サンプル]。f64 で計算する（L の境目で 1 本ずれないように）。
pub fn f0_of(b0: u8, law: PitchLaw, rate: Rate) -> f64 {
    let half = if rate == Rate::R2000 { 0.5 } else { 0.0 };
    let b = b0 as f64 + half;
    match law {
        PitchLaw::Chip => (-4.24734 - 0.021762 * (b + 0.5)).exp2(),
        PitchLaw::AmbePlus => (-4.258322 - 0.021770 * b).exp2(),
    }
}

/// 実チップの L の則: max(9, ⌊0.46288/f0⌋)、上限 56。
pub fn chip_l(f0: f64) -> usize {
    ((0.46288 / f0) as usize).clamp(9, MAX_L)
}

/// ピッチ b0 → (f0 [周期/サンプル], ω0 [rad/サンプル], L)。
pub fn pitch(b0: u8, cfg: &ParamConfig) -> (f32, f32, usize) {
    let f0 = f0_of(b0, cfg.pitch, cfg.rate);
    let l = match cfg.l_rule {
        LRule::Chip => chip_l(f0),
        LRule::Mbelib => {
            (L_TABLE_MBELIB[(b0 as usize).min(L_TABLE_MBELIB.len() - 1)] as usize).clamp(9, MAX_L)
        }
    };
    (f0 as f32, TAU * f0 as f32, l)
}

/// 有声/無声の番号 b1 → 高調波ごとの有声/無声（添字 1..=l）。
pub fn voicing(b1: u8, f0: f32, l: usize) -> [bool; MAX_L + 1] {
    let row = &VUV[(b1 & 0xf) as usize];
    let mut v = [false; MAX_L + 1];
    for (idx, vi) in v.iter_mut().enumerate().take(l + 1).skip(1) {
        let band = ((idx as f32 * 16.0 * f0) as usize).min(7);
        *vi = row[band] == 1;
    }
    v
}

/// D-STAR のパラメータの復号器。予測の記憶（γ̃(−1)、Λ̃l(−1)、L̃(−1)）を持つ。
#[derive(Clone, Debug)]
pub struct ParamDecoder {
    cfg: ParamConfig,
    gamma_prev: f32,
    lambda_prev: [f32; MAX_L + 1],
    l_prev: usize,
}

impl Default for ParamDecoder {
    fn default() -> Self {
        Self::new(ParamConfig::default())
    }
}

impl ParamDecoder {
    pub fn new(cfg: ParamConfig) -> Self {
        Self {
            cfg,
            gamma_prev: 0.0,
            lambda_prev: [INITIAL_LAMBDA; MAX_L + 1],
            l_prev: INITIAL_L,
        }
    }

    pub fn config(&self) -> &ParamConfig {
        &self.cfg
    }

    /// 利得の値（記憶を変えない）。
    fn gain(&self, b2: u8) -> f32 {
        let b2 = (b2 & 0x3f) as usize;
        let (lo, hi) = match self.cfg.rate {
            Rate::R2400 => (b2, b2),
            Rate::R2000 => (b2 & !1, b2 | 1),
        };
        match self.cfg.gain {
            GainMode::Differential => 0.5 * (DG[lo] + DG[hi]) + 0.5 * self.gamma_prev,
            GainMode::DifferentialApGain => {
                0.25 * (AP_GAIN64[lo] as f32 + AP_GAIN64[hi] as f32) * Q11 + 0.5 * self.gamma_prev
            }
            GainMode::Absolute => 0.5 * (AP_GAIN64[lo] as f32 + AP_GAIN64[hi] as f32) * Q11,
        }
    }

    /// 音声（`noise = false`）か背景雑音（`noise = true`、全帯域を無声）のフレームを復号し、予測の記憶を更新する。
    /// 呼ぶのは有効な音声・背景雑音のフレームだけ（消失・トーン・繰り返しでは呼ばない）。`m` は式 46 の線形振幅（強調の前）。
    pub fn decode(&mut self, f: &Fields, noise: bool) -> MbeParams {
        let (f0, w0, l) = pitch(f.b0 & 0x7f, &self.cfg);
        let voiced = if noise {
            [false; MAX_L + 1]
        } else {
            voicing(f.b1, f0, l)
        };
        let gamma = self.gain(f.b2);

        // §4.4.2: G̃1 = 0、G̃2..4 = PRBA24[b3]、G̃5..8 = PRBA58[b4]
        let mut g = [0.0f32; 9];
        g[2..5].copy_from_slice(&PRBA24[(f.b3 & 0x1ff) as usize]);
        g[5..9].copy_from_slice(&PRBA58[(f.b4 & 0x7f) as usize]);
        let hoc = [
            &HOC_B5[(f.b5 & 0xf) as usize],
            &HOC_B6[(f.b6 & 0xf) as usize],
            &HOC_B7[(f.b7 & 0xf) as usize],
            &HOC_B8[((f.b8 & 0x7) << 1) as usize],
        ];
        let t = residuals_from(&g, hoc, &LMPRBL[l], l);
        let lambda =
            predict_log_amplitudes(&t, l, gamma, PREDICTION, &self.lambda_prev, self.l_prev);
        let unvoiced = self.cfg.unvoiced_scale * 0.2046 / w0.sqrt();
        let p = MbeParams {
            kind: ParamKind::Voice,
            w0,
            l,
            voiced,
            log2_m: lambda,
            m: linear_amplitudes_scaled(&lambda, &voiced, l, unvoiced),
            gamma,
        };
        self.gamma_prev = gamma;
        self.lambda_prev = lambda;
        self.l_prev = l;
        p
    }
}
