//! AMBE+ 4000 の欄 → MBE パラメータ（予測の記憶に入る値と、前半・後半フレームの合成用の値）。
//!
//! # 出自と読み（PROVENANCE.md 第 2 期 A1 に測定値つきで記録）
//! - ピッチ: f0 = 2^(−4.258322 − 0.021770·b0) [周期/サンプル]（チップで測った則。`ambeplus.c` の `AP_W0_A/B`）、
//!   ω0 = 2π f0、L = min(56, ⌊0.4725/f0⌋)（約 3780Hz まで。同じく `ambeplus.c`）。b0 = 0 で L = 9、b0 = 124（背景雑音）で 56。
//! - 有声/無声: 6 帯域の旗を 500Hz 幅の 8 帯域へ {0,1,1,2,3,4,4,5} で写し（`ambeplus.c` の `vuv6_pattern`。帯の中心の周波数を
//!   含む 6 帯域の旗）、高調波 l は帯 ⌊16 l f0⌋ の旗（BABA-1 式 5 の帯の割り当て。0.4725 < 0.5 なので帯は 0..=7）。
//!   背景雑音（b0 = 124）は全高調波を無声にする。
//! - 利得: [`GainMode`]。絶対値 γ = AP_GAIN64[b2]/2048、差分 γ = AP_GAIN64[b2]/4096 + 0.5 γ(−1)（設計 §6）。
//!   AP_GAIN64 は Q11 の log2（`ambeplus_tables.c` の注記「Q11」、PRBA と同じ単位）。
//! - 対数振幅: BABA-1 §4.4（式 27〜45）の手順を、AMBE+ の表（PRBA24/58 = mbelib の `AmbePlusPRBA24/58` = `AP_PRBA24/58`、
//!   高次係数 = `AP4_HOC`（Q11、各 32 個）、ブロック長 = mbelib の `AmbePlusLmprbl`（AMBE+2 の付属書 C と全行一致））と
//!   予測係数 0.8（`ambeplus.c` の `AP_RHO`）で。`halfrate::params` と同じ関数を使う。
//!   高次係数はブロック長 J̃i − 2 個まで（最大 4 個）入る（式 37 の読みは半速度と同じ）。
//! - 線形振幅: BABA-1 式 46 と同じ形。無声の係数は [`UNVOICED_SCALE`] の doc。
//! - 4000 bps の補正（予測の記憶には入らない。`ambeplus.c` の `interp`・`layer2`・`layer2x`）:
//!   - 前半フレームのピッチ: 前のフレームと今のピッチの**幾何平均**（b0 の平均 (b0(−1) + b0(0))/2 をピッチ則に入れた値。
//!     前の有効なフレームが無ければ今の値）。前半フレームの L・有声/無声はこのピッチから決める（今の b1 を使う）。
//!     第 3 期 課題 H で決めた（PROVENANCE.md）: `ambeplus.c` の `interp` が「前半の L と今の L の小さい方」まで足す＝前半が自分の
//!     L を持つこと、`crates/ambe-plus` を外から動かしたピッチの切り替えの試験（`examples/hb_ambeplus_pitch.rs`）で前半の区間が
//!     中間のピッチになること（今のピッチの読みとは 7 組すべてで食い違う）、T79 の録音で 160 サンプルの LSD が 0.9dB 良くなること。
//!   - 前半フレームの包絡 = 前のフレームの記憶 Λ̃l(−1) と今の Λ̃l(0) の平均（`ambeplus.c` の注記「the engine's first half-frame
//!     envelope is the mean of the previous and the current one」）。どちらも BABA-1 式 40・41 の線形補間（式 44・45 の端の埋め方）で
//!     前半の L の格子へ写してから平均する（本実装の読み）。
//!   - 補間（ビット 38–39 の番号 i）: Λ ← Λ + a_i·(Λ̃(0) − Λ) + g_i、a_i = AP4_INTERP[i][0]/4096、g_i = AP4_INTERP[i][1]·[`REFINE_Q`]。
//!     `ambeplus.c` の `interp` と同じく、添字 l は前半と今で同じ番号どうし（写さない）で、l ≤ min(前半の L, 今の L) にだけ足す。
//!   - 第 2 層（ビット 40–49、利得の番号 g と VQ の番号 v）: 半フレーム h（0 = 前半・1 = 後半）に
//!     d_l = G_h[g]·Q + (AP4_L2_SCALE[h]/4096)·Σ_{k=1}^{10} AP4_L2_VQ[v][k−1]·Q·cos(π k (l − ½)/L)（l = 1..L）を足す。
//!     G_0 = AP4_L2_GAIN、G_1 = AP4_L2_GAIN_B。
//!     第 2 層の L は半フレームそれぞれの L（前半は前半の L）。
//!   - 第 2 層の続き（ビット 66・67–78）: 前半フレームに Σ_q Σ_{k=1}^{16} AP4_L2X_VQ[16q + 欄_q][k−1]·Q·cos(π k (l − ½)/L)。
//!   - Q（表の値 → log2）は [`REFINE_Q`]。⚠`ambeplus.c` の注記は「Q12」だが、外から動かした測定で決めた（doc を参照）。
//!   - ⚠これらの表は逆コンパイル由来の合成器に当てはめた暫定値（設計 §4）。
//!   - 順序: `ambeplus.c` は合成器のスペクトルのピークの抑え（BABA §8 の強調に当たる）の**後**に補正を足すが、本実装は
//!     補正を足した値を返し、強調は復号器（`ambeplus::decoder`）が半フレームごとに掛ける（強調は合成に使う振幅に掛けるもの、と揃えた）。

use crate::halfrate::params::{
    linear_amplitudes_scaled, predict_log_amplitudes, resample_previous, residuals_from,
};
use crate::tables::ambeplus::{
    AP_GAIN64, AP4_HOC, AP4_INTERP, AP4_L2_GAIN, AP4_L2_GAIN_B, AP4_L2_SCALE, AP4_L2_VQ,
    AP4_L2X_VQ, LMPRBL, PRBA24, PRBA58,
};
use crate::types::{MAX_L, MbeParams, ParamKind};

use super::frame::Fields;

const TAU: f32 = 2.0 * core::f32::consts::PI;
const PI: f32 = core::f32::consts::PI;

/// ピッチ則 f0 = 2^(A + B·b0)。
const PITCH_A: f64 = -4.258322;
const PITCH_B: f64 = -0.021770;
/// L = min(56, ⌊L_NUM / f0⌋)。
const L_NUM: f64 = 0.4725;
/// 対数振幅の予測係数（`AP_RHO` = 0.8）。
pub const PREDICTION: f32 = 0.8;
/// Q11 の表（AP_GAIN64・AP4_HOC）→ log2。
const Q11: f32 = 1.0 / 2048.0;
/// 重み（AP4_INTERP の a、AP4_L2_SCALE）は `ambeplus.c` が明示的に /4096 する無次元の量。
const WEIGHT_Q: f32 = 1.0 / 4096.0;
/// 補正の加算の項（AP4_INTERP の g、AP4_L2_GAIN・AP4_L2_GAIN_B・AP4_L2_VQ・AP4_L2X_VQ）→ log2。
///
/// `ambeplus.c` の注記は「Q12」だが、加算の先の値（合成器の対数振幅）の単位は注記に無い。
/// `crates/ambe-plus` を外から動かし、ビット 40–42 だけを変えたフレームの出力の音量の差を Q11 / Q12 の予測と比べて決めた
/// （PROVENANCE.md 第 2 期 A1「Q の測定」、`examples/ambeplus_probe.rs`）: ambe-plus は前半・後半の差を 1 フレーム全体へ
/// ならして出す（前半 80 サンプルと後半 80 サンプルの変化がほぼ同じ）ので、予測は 2 つの半フレームの変化の平均で比べる。
/// 例（b0 = 76、g = 0 の g = 4 との差）: 測定 −5.51dB、Q11 の予測 −5.59dB、Q12 の予測 −2.80dB。g = 0〜3・5 の 5 試行で
/// Q11 は ±0.3dB 以内、Q12 は 2 倍ずれる ⟹ 合成器の対数振幅は Q11 の log2 で、加算の表も Q11 として読む（注記の「Q12」は採らない）。
pub const REFINE_Q: f32 = 1.0 / 2048.0;
/// 無声の高調波の係数（BABA-1 式 46 の 0.2046/√ω0 に掛ける倍率）。
///
/// `crates/ambe-plus` を外から動かし、全帯域を無声にしたフレームと全帯域を有声にしたフレーム（ほかの欄は同じ）の音量の比を
/// 本実装の比と比べて決めた（PROVENANCE.md 第 2 期 A1「無声の大きさ」）: b0 = 0〜120 の 16 点 × 8 フレームで、
/// （ambe-plus の 全無声 − 全有声）−（本実装の同じ差）の平均 −0.39dB、b0 ごとの平均は −1.7〜+0.3dB でピッチの向きの傾きは無い
/// ⟹ BABA-1 式 46 の係数のまま（倍率 1）。−0.4dB は逆コンパイル由来の合成器に合わせる量なので当て込まない（設計 §8）。
pub const UNVOICED_SCALE: f32 = 1.0;
/// 予測の記憶の初期値（BABA-1 式 45 の下と同じ: Λ̃l(−1) = 1、L̃(−1) = 15。AMBE+ の初期値は不明なので半速度に揃えた）。
const INITIAL_LAMBDA: f32 = 1.0;
const INITIAL_L: usize = 15;

/// 利得 b2 の読み方（設計 §6）。既定は `Absolute`（T79 の実通話で比べ、利用者の聞き比べでも採った。PROVENANCE.md 第 2 期 A2）。
#[derive(Clone, Copy, Debug, PartialEq, Eq, Default)]
pub enum GainMode {
    /// γ = AP_GAIN64[b2]/2048（`ambeplus.c` の読み）
    #[default]
    Absolute,
    /// γ = AP_GAIN64[b2]/4096 + 0.5 γ(−1)（D-Star の実チップの判定と同じ形）
    Differential,
}

/// 1 フレームのパラメータ。
#[derive(Clone, Debug)]
pub struct FrameParams {
    /// 予測の記憶に入る値（補正の前。`log2_m` が Λ̃l(0)、`m` は式 46 の線形振幅）
    pub memory: MbeParams,
    /// 前半フレーム（サンプル 0..80）の合成用の値（ピッチ = 前と今の幾何平均、その L の格子で 前と今の包絡の平均 + 補間 + 第 2 層 + 続き）
    pub first_half: MbeParams,
    /// 後半フレーム（サンプル 80..160）の合成用の値（今の包絡 + 第 2 層）
    pub second_half: MbeParams,
}

/// ピッチ b0 → (f0 [周期/サンプル], ω0 [rad/サンプル], L)。
/// L は f64 で計算する（`ambeplus.c` と同じく倍精度で ⌊0.4725/f0⌋ を取る。f32 だと境目の b0 で 1 本ずれうる）。
pub fn pitch(b0: u8) -> (f32, f32, usize) {
    pitch_at(b0 as f64)
}

/// ピッチ則を b0 の実数値で（前半フレームの幾何平均のピッチ = b0 の平均）。
fn pitch_at(b0: f64) -> (f32, f32, usize) {
    let f0 = (PITCH_A + PITCH_B * b0).exp2();
    let l = ((L_NUM / f0) as usize).clamp(9, MAX_L);
    (f0 as f32, TAU * f0 as f32, l)
}

/// 6 帯域の旗 b1（ビット 5 = 最低域）→ 高調波ごとの有声/無声（添字 1..=l）。
pub fn voicing(b1: u8, f0: f32, l: usize) -> [bool; MAX_L + 1] {
    const MAP: [u8; 8] = [0, 1, 1, 2, 3, 4, 4, 5];
    let mut v = [false; MAX_L + 1];
    for (idx, vi) in v.iter_mut().enumerate().take(l + 1).skip(1) {
        let band = ((idx as f32 * 16.0 * f0) as usize).min(7);
        *vi = (b1 >> (5 - MAP[band])) & 1 == 1;
    }
    v
}

/// 前半フレームの補正を 1 つずつ外す切り分け用の旗（第 3 期 課題 A の調査用。既定はすべて false = 通常の復号）。
#[doc(hidden)]
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct FirstHalfAblation {
    /// 前半のピッチに今の b0 を使う（幾何平均にしない）
    pub current_pitch: bool,
    /// 前半の包絡に今の Λ̃l(0) だけを使う（前と今の平均にしない）
    pub current_envelope: bool,
    /// 補間（ビット 38–39）を足さない
    pub no_interp: bool,
    /// 第 2 層（ビット 40–49）を前半に足さない
    pub no_layer2: bool,
    /// 第 2 層の続き（ビット 66・67–78）を足さない
    pub no_layer2x: bool,
    /// 第 2 層の続きの量を半分にする（Q12 の読み）
    pub layer2x_half: bool,
    /// 第 2 層の DCT の項（ビット 43–49）の量を半分にする（前半・後半とも。利得の項は変えない）
    pub layer2_shape_half: bool,
}

/// AMBE+ 4000 のパラメータの復号器。予測の記憶（γ̃(−1)、Λ̃l(−1)、L̃(−1)）を持つ。
#[derive(Clone, Debug)]
pub struct ParamDecoder {
    mode: GainMode,
    ablation: FirstHalfAblation,
    gamma_prev: f32,
    lambda_prev: [f32; MAX_L + 1],
    l_prev: usize,
    /// 前の有効なフレームの b0（前半フレームのピッチ用。最初のフレームの前は無い）
    b0_prev: Option<u8>,
}

impl Default for ParamDecoder {
    fn default() -> Self {
        Self::new(GainMode::default())
    }
}

impl ParamDecoder {
    pub fn new(mode: GainMode) -> Self {
        Self {
            mode,
            ablation: FirstHalfAblation::default(),
            gamma_prev: 0.0,
            lambda_prev: [INITIAL_LAMBDA; MAX_L + 1],
            l_prev: INITIAL_L,
            b0_prev: None,
        }
    }

    pub fn mode(&self) -> GainMode {
        self.mode
    }

    /// 切り分け用（[`FirstHalfAblation`]）。
    #[doc(hidden)]
    pub fn set_ablation(&mut self, a: FirstHalfAblation) {
        self.ablation = a;
    }

    /// 音声（`noise = false`）か背景雑音（`noise = true`、全帯域を無声）のフレームを復号し、予測の記憶を更新する。
    /// 呼ぶのは有効な音声・背景雑音のフレームだけ（消失・トーン・繰り返しでは呼ばない）。
    pub fn decode(&mut self, f: &Fields, noise: bool) -> FrameParams {
        let (f0, w0, l) = pitch(f.b0 & 0x7f);
        let voiced = if noise {
            [false; MAX_L + 1]
        } else {
            voicing(f.b1 & 0x3f, f0, l)
        };
        let g = AP_GAIN64[(f.b2 & 0x3f) as usize] as f32;
        let gamma = match self.mode {
            GainMode::Absolute => g * Q11,
            GainMode::Differential => 0.5 * g * Q11 + 0.5 * self.gamma_prev,
        };

        // §4.4.2: G̃1 = 0、G̃2..4 = PRBA24[b3]、G̃5..8 = PRBA58[b4]
        let mut gv = [0.0f32; 9];
        gv[2..5].copy_from_slice(&PRBA24[(f.b3 & 0x1ff) as usize]);
        gv[5..9].copy_from_slice(&PRBA58[(f.b4 & 0x7f) as usize]);
        let hoc: [[f32; 4]; 4] = core::array::from_fn(|k| {
            let row = &AP4_HOC[k][(f.hoc[k] & 0x1f) as usize];
            core::array::from_fn(|j| row[j] as f32 * Q11)
        });
        let t = residuals_from(&gv, [&hoc[0], &hoc[1], &hoc[2], &hoc[3]], &LMPRBL[l], l);
        let lambda =
            predict_log_amplitudes(&t, l, gamma, PREDICTION, &self.lambda_prev, self.l_prev);

        // 前半フレームのピッチ = 前と今の幾何平均（b0 の平均）。L・有声/無声もそこから
        let b0 = f.b0 & 0x7f;
        let b0_first = match self.b0_prev {
            Some(p) if !self.ablation.current_pitch => 0.5 * (p as f64 + b0 as f64),
            _ => b0 as f64,
        };
        let (f0_first, w0_first, l_first) = pitch_at(b0_first);
        let voiced_first = if noise {
            [false; MAX_L + 1]
        } else {
            voicing(f.b1 & 0x3f, f0_first, l_first)
        };
        // 前半フレームの包絡: 前の記憶と今の平均（どちらも前半の格子へ写す。ピッチが同じなら写しは恒等）
        let prev = resample_previous(&self.lambda_prev, self.l_prev, l_first);
        let cur = resample_previous(&lambda, l, l_first);
        let mut first = [0.0f32; MAX_L + 1];
        for idx in 1..=l_first {
            first[idx] = if self.ablation.current_envelope {
                cur[idx]
            } else {
                0.5 * (prev[idx] + cur[idx])
            };
        }
        // 補間（ビット 38–39）: 同じ番号どうし、l ≤ min(前半の L, 今の L)（`ambeplus.c` の `interp`）
        let [a, gi] = AP4_INTERP[(f.interp & 3) as usize];
        let a = a as f32 * WEIGHT_Q;
        let gi = gi as f32 * REFINE_Q;
        if !self.ablation.no_interp {
            for idx in 1..=l_first.min(l) {
                first[idx] += a * (lambda[idx] - first[idx]) + gi;
            }
        }
        let mut second = lambda;
        let shape = if self.ablation.layer2_shape_half {
            0.5
        } else {
            1.0
        };
        if !self.ablation.no_layer2 {
            add_layer2(&mut first, f, l_first, 0, shape);
        }
        add_layer2(&mut second, f, l, 1, shape);
        if !self.ablation.no_layer2x {
            let k = if self.ablation.layer2x_half { 0.5 } else { 1.0 };
            add_layer2x(&mut first, f, l_first, k);
        }

        let mk = |w0: f32, l: usize, voiced: [bool; MAX_L + 1], log2_m: [f32; MAX_L + 1]| {
            let unvoiced = UNVOICED_SCALE * 0.2046 / w0.sqrt();
            MbeParams {
                kind: ParamKind::Voice,
                w0,
                l,
                voiced,
                log2_m,
                m: linear_amplitudes_scaled(&log2_m, &voiced, l, unvoiced),
                gamma,
            }
        };
        let out = FrameParams {
            memory: mk(w0, l, voiced, lambda),
            first_half: mk(w0_first, l_first, voiced_first, first),
            second_half: mk(w0, l, voiced, second),
        };
        self.gamma_prev = gamma;
        self.lambda_prev = lambda;
        self.l_prev = l;
        self.b0_prev = Some(b0);
        out
    }
}

/// 第 2 層（ビット 40–49）: 半フレーム `half`（0 = 前半、1 = 後半）の利得の項と DCT 係数 1..10。
fn add_layer2(x: &mut [f32; MAX_L + 1], f: &Fields, l: usize, half: usize, shape: f32) {
    let gain = if half == 0 {
        &AP4_L2_GAIN
    } else {
        &AP4_L2_GAIN_B
    };
    let g = gain[(f.l2_gain & 7) as usize] as f32 * REFINE_Q;
    let scale = AP4_L2_SCALE[half] as f32 * WEIGHT_Q;
    let vq = &AP4_L2_VQ[(f.l2_vq & 0x7f) as usize];
    for (idx, xi) in x.iter_mut().enumerate().take(l + 1).skip(1) {
        let d: f32 = (1..=10)
            .map(|k| vq[k - 1] as f32 * dct_basis(k, idx, l))
            .sum();
        *xi += g + shape * scale * d * REFINE_Q;
    }
}

/// 第 2 層の続き（ビット 66・67–78）: 前半フレームの DCT 係数 1..16 の 4 つの VQ の和。
fn add_layer2x(x: &mut [f32; MAX_L + 1], f: &Fields, l: usize, k_scale: f32) {
    let rows = [
        &AP4_L2X_VQ[(f.l2x[0] & 0xf) as usize],
        &AP4_L2X_VQ[16 + (f.l2x[1] & 0xf) as usize],
        &AP4_L2X_VQ[32 + (f.l2x[2] & 0xf) as usize],
        &AP4_L2X_VQ[48 + (f.l2x_bit & 1) as usize],
    ];
    for (idx, xi) in x.iter_mut().enumerate().take(l + 1).skip(1) {
        let mut d = 0.0f32;
        for row in rows {
            for k in 1..=16 {
                d += row[k - 1] as f32 * dct_basis(k, idx, l);
            }
        }
        *xi += k_scale * d * REFINE_Q;
    }
}

/// cos(π k (l − ½)/L)（l = 1..L。`ambeplus.c` の 0 起点の (l + 0.5) と同じ）。
fn dct_basis(k: usize, idx: usize, l: usize) -> f32 {
    (PI * k as f32 * (idx as f32 - 0.5) / l as f32).cos()
}
