//! 欄 b0..b8 → MBE パラメータ（BABA-1 §4.1 基本周波数、§4.2 有声/無声、§4.4 スペクトル振幅）。
//!
//! 式番号はすべて TIA-102.BABA-1 のもの。対数振幅の予測（式 40〜45、係数 0.65）は BABA-1 §4.4.3 に
//! 半速度用として自己完結に書かれているので、全速度（BABA §6.4）の式は使っていない。
//!
//! 呼び出し側との約束: [`ParamDecoder::decode_voice`] は**音声フレームにだけ**呼ぶ。トーン・消失・繰り返しの
//! フレームでは呼ばない（γ̃(−1) と Λ̃l(−1) は「最後の有効な音声フレーム」の値でなければならない。式 26・式 43 の下）。
//! 無音フレームは [`ParamDecoder::decode_silence`] で振幅だけ復号し、記憶は変えない（§4.1・§4.3 末尾）。

use crate::halfrate::VoiceFields;
use crate::tables::halfrate::{
    DG, HOC_B5, HOC_B6, HOC_B7, HOC_B8, L_TABLE, LMPRBL, PRBA24, PRBA58, VUV, W0_TABLE,
};
use crate::types::{MAX_L, MbeParams, ParamKind};

const TAU: f32 = 2.0 * core::f32::consts::PI;
const PI: f32 = core::f32::consts::PI;

/// 音声フレームの b0 の上限（表 4: 0〜119）。
const MAX_VOICE_B0: usize = 119;
/// 対数振幅の予測係数（式 43）。
const PREDICTION: f32 = 0.65;
/// 予測の記憶の初期値（式 45 の下: Λ̃l(−1) = 1、L̃(−1) = 15）。
const INITIAL_LAMBDA: f32 = 1.0;
const INITIAL_L: usize = 15;

/// 付属書 A の b0 → ω0 [rad/サンプル]。表は ω0/2π [周期/サンプル] を持つので 2π 倍する。
/// b0 が 119 を超えるときは 119 として扱う（音声フレームの範囲外）。
pub fn w0_from_b0(b0: usize) -> f32 {
    TAU * W0_TABLE[b0.min(MAX_VOICE_B0)]
}

/// 半速度のパラメータの復号器。予測の記憶（γ̃(−1)、Λ̃l(−1)、L̃(−1)）を持つ。
#[derive(Clone, Debug)]
pub struct ParamDecoder {
    /// γ̃(−1): 最後の有効な音声フレームの利得（式 26）
    gamma_prev: f32,
    /// Λ̃l(−1)、添字 1..=prev_l を使う（式 43）
    lambda_prev: [f32; MAX_L + 1],
    /// L̃(−1)
    l_prev: usize,
    /// 最後の有効な音声フレームのパラメータ（繰り返し用）
    prev: MbeParams,
}

impl Default for ParamDecoder {
    fn default() -> Self {
        Self::new()
    }
}

impl ParamDecoder {
    /// BABA-1 の初期値: γ̃(−1) = 0（式 26 の下）、Λ̃l(−1) = 1・L̃(−1) = 15（式 45 の下）。
    /// 音声フレームを受ける前の [`previous`](Self::previous) は無音フレームの値（§4.1 式 1〜3、振幅 0）。
    pub fn new() -> Self {
        Self {
            gamma_prev: 0.0,
            lambda_prev: [INITIAL_LAMBDA; MAX_L + 1],
            l_prev: INITIAL_L,
            prev: MbeParams::silence(),
        }
    }

    /// 音声フレームを復号し、予測の記憶を更新する。`m` は式 46 の線形振幅（強調の前）。
    /// 欄は幅でマスクする。b0 > 119 は呼び出し側の誤りで、debug ビルドでは止め、release では 119 として扱う。
    pub fn decode_voice(&mut self, f: &VoiceFields) -> MbeParams {
        debug_assert!(
            f.b[0] as usize <= MAX_VOICE_B0,
            "音声フレームでない b0 = {}",
            f.b[0]
        );
        let b0 = (f.b[0] as usize).min(MAX_VOICE_B0);
        let f0 = W0_TABLE[b0];
        let w0 = w0_from_b0(b0);
        let l = L_TABLE[b0] as usize;

        // 式 7: ṽl = ν_{jl}(b1)、jl = ⌊16 l ω0 / 2π⌋（式 5。印刷は l が抜けているが、l ごとの添字なので l を掛ける）
        let vuv = &VUV[(f.b[1] & 0x1f) as usize];
        let mut voiced = [false; MAX_L + 1];
        for (idx, v) in voiced.iter_mut().enumerate().take(l + 1).skip(1) {
            let j = ((idx as f32) * 16.0 * f0) as usize;
            *v = vuv[j.min(7)] == 1;
        }

        let gamma = self.gain(f);
        let log2_m = self.log_amplitudes(f, l, gamma);
        let m = linear_amplitudes(&log2_m, &voiced, l, w0);

        let p = MbeParams {
            kind: ParamKind::Voice,
            w0,
            l,
            voiced,
            log2_m,
            m,
            gamma,
        };
        self.gamma_prev = gamma;
        self.lambda_prev = log2_m;
        self.l_prev = l;
        self.prev = p.clone();
        p
    }

    /// 無音フレーム（b0 = 124）を復号する。ω0・L・ṽl は §4.1 式 1〜3、振幅は音声と同じ §4.4 の手順。
    /// 予測の記憶と γ̃(−1) は変えない（§4.3 末尾、式 26 の下）。
    pub fn decode_silence(&self, f: &VoiceFields) -> MbeParams {
        let mut p = MbeParams::silence();
        p.gamma = self.gain(f);
        p.log2_m = self.log_amplitudes(f, p.l, p.gamma);
        p.m = linear_amplitudes(&p.log2_m, &p.voiced, p.l, p.w0);
        p
    }

    /// 最後の有効な音声フレームの値（解析用の便宜の参照）。音声フレームがまだ無ければ無音フレームの値。
    /// `m` は強調の**前**の写し（`decode_voice` が返した値そのもの）。
    /// 復号器（`halfrate::decoder`）の繰り返しはこれを使わない: 式 64 の M̄l(−1) は強調と適応平滑の γ_M の後の値なので、
    /// 復号器が合成に使った値を自分で保存する。
    pub fn previous(&self) -> &MbeParams {
        &self.prev
    }

    /// 式 26: γ̃(0) = Δ̃γ + 0.5 γ̃(−1)、Δ̃γ は付属書 D の b2 の値。
    fn gain(&self, f: &VoiceFields) -> f32 {
        DG[(f.b[2] & 0x1f) as usize] + 0.5 * self.gamma_prev
    }

    /// §4.4.2〜4.4.3: b3..b8 → 予測残差 T̃l → 対数振幅 Λ̃l(0)（式 27〜45）。添字 1..=l を埋める。
    fn log_amplitudes(&self, f: &VoiceFields, l: usize, gamma: f32) -> [f32; MAX_L + 1] {
        let t = residuals(f, l);
        predict_log_amplitudes(&t, l, gamma, PREDICTION, &self.lambda_prev, self.l_prev)
    }
}

/// 式 40〜45: 予測残差 T̃l と利得 γ̃(0) と前フレームの記憶 Λ̃l(−1)・L̃(−1) から Λ̃l(0)（添字 1..=l）。
/// `rho` は式 43 の予測係数（半速度は 0.65、AMBE+ 4000 は 0.8）。`ambeplus::params` と共有する。
pub(crate) fn predict_log_amplitudes(
    t: &[f32; MAX_L + 1],
    l: usize,
    gamma: f32,
    rho: f32,
    lambda_prev: &[f32; MAX_L + 1],
    l_prev: usize,
) -> [f32; MAX_L + 1] {
    // 式 44・45: 範囲外の Λ̃(−1) は端の値で埋める
    let lp = l_prev;
    let prev = |i: usize| -> f32 {
        if i == 0 {
            lambda_prev[1]
        } else if i > lp {
            lambda_prev[lp]
        } else {
            lambda_prev[i]
        }
    };

    // 式 40・41 と式 43 の予測の項 (1 − δ̃l) Λ̃⌊k̃l⌋(−1) + δ̃l Λ̃⌊k̃l⌋+1(−1)
    let mut pred = [0.0f32; MAX_L + 1];
    let mut pred_sum = 0.0f32;
    for (idx, p) in pred.iter_mut().enumerate().take(l + 1).skip(1) {
        // k̃l = L̃(−1)/L̃(0) · l。整数の積を先に取り、割り切れるときに誤差を出さない
        let k = (lp * idx) as f32 / l as f32;
        let kf = k.floor();
        let d = k - kf;
        let ki = kf as usize;
        *p = (1.0 - d) * prev(ki) + d * prev(ki + 1);
        pred_sum += *p;
    }

    // 式 42: Γ̃ = γ̃(0) − 0.5 log2 L̃ − (1/L̃) Σ T̃λ
    let t_mean = t[1..=l].iter().sum::<f32>() / l as f32;
    let big_gamma = gamma - 0.5 * (l as f32).log2() - t_mean;

    // 式 43
    let mut lambda = [0.0f32; MAX_L + 1];
    let pred_mean = rho * pred_sum / l as f32;
    for idx in 1..=l {
        lambda[idx] = t[idx] + rho * pred[idx] - pred_mean + big_gamma;
    }
    lambda
}

/// 式 40・41 の線形補間で、前フレームの Λ̃l(−1)（本数 `l_prev`）を本数 `l` の格子へ写す（式 44・45 の端の埋め方）。
/// 予測の項 (1 − δ̃l) Λ̃⌊k̃l⌋(−1) + δ̃l Λ̃⌊k̃l⌋+1(−1) そのもの（係数を掛ける前）。`ambeplus::params` が前半フレームの包絡に使う。
pub(crate) fn resample_previous(
    lambda_prev: &[f32; MAX_L + 1],
    l_prev: usize,
    l: usize,
) -> [f32; MAX_L + 1] {
    let lp = l_prev;
    let prev = |i: usize| -> f32 {
        if i == 0 {
            lambda_prev[1]
        } else if i > lp {
            lambda_prev[lp]
        } else {
            lambda_prev[i]
        }
    };
    let mut out = [0.0f32; MAX_L + 1];
    for (idx, p) in out.iter_mut().enumerate().take(l + 1).skip(1) {
        let k = (lp * idx) as f32 / l as f32;
        let kf = k.floor();
        let d = k - kf;
        let ki = kf as usize;
        *p = (1.0 - d) * prev(ki) + d * prev(ki + 1);
    }
    out
}

/// 式 27〜39: b3..b8 → 予測残差 T̃l（添字 1..=l）。ブロック長は付属書 C。
fn residuals(f: &VoiceFields, l: usize) -> [f32; MAX_L + 1] {
    // §4.4.2: G̃1 = 0、G̃2..4 = 付属書 E[b3]、G̃5..8 = 付属書 F[b4]（添字 1..=8）
    let mut g = [0.0f32; 9];
    g[2..5].copy_from_slice(&PRBA24[(f.b[3] & 0x1ff) as usize]);
    g[5..9].copy_from_slice(&PRBA58[(f.b[4] & 0x7f) as usize]);

    // 付属書 G の表と b5..b8（式 37 の H̃i,j）
    let hoc: [&[f32; 4]; 4] = [
        &HOC_B5[(f.b[5] & 0x1f) as usize],
        &HOC_B6[(f.b[6] & 0x0f) as usize],
        &HOC_B7[(f.b[7] & 0x0f) as usize],
        &HOC_B8[(f.b[8] & 0x07) as usize],
    ];
    residuals_from(&g, hoc, &LMPRBL[l], l)
}

/// 式 27〜39 の本体: PRBA ベクトル G̃1..8（添字 1..=8、G̃1 = 0）と高次係数 H̃i（4 本）とブロック長 J̃i（付属書 C の行）から
/// 予測残差 T̃l（添字 1..=l）。`ambeplus::params` と共有する。
pub(crate) fn residuals_from(
    g: &[f32; 9],
    hoc: [&[f32; 4]; 4],
    lens: &[u8; 4],
    l: usize,
) -> [f32; MAX_L + 1] {
    // 式 27・28: R̃i = Σ α(m) G̃m cos[π(m−1)(i−½)/8]
    let mut r = [0.0f32; 9];
    for (i, ri) in r.iter_mut().enumerate().skip(1) {
        *ri = (1..=8)
            .map(|m| alpha(m) * g[m] * (PI * (m - 1) as f32 * (i as f32 - 0.5) / 8.0).cos())
            .sum();
    }

    let mut t = [0.0f32; MAX_L + 1];
    let mut pos = 1;
    let inv_sqrt2 = core::f32::consts::FRAC_1_SQRT_2;
    for blk in 0..4 {
        let ji = lens[blk] as usize;
        // C̃i,k（添字 1..=ji）。ブロック長は最大 17（付属書 C）
        let mut c = [0.0f32; MAX_L + 1];
        // 式 29〜36: C̃i,1 = (R̃_{2i−1} + R̃_{2i})/2、C̃i,2 = (R̃_{2i−1} − R̃_{2i})/(2√2)
        let (ra, rb) = (r[2 * blk + 1], r[2 * blk + 2]);
        c[1] = 0.5 * (ra + rb);
        c[2] = 0.5 * inv_sqrt2 * (ra - rb);
        // 式 37: 印刷は「H̃i,k−2、2 ≤ k ≤ J̃i かつ k ≤ 4」だが、k = 2 は式 29〜36 が与え、H̃ は 4 要素
        // （§4.3.2 の Ĥi,j = Ĉi,j+2）なので、3 ≤ k ≤ min(J̃i, 6) で C̃i,k = H̃i,k−2、k > 6 は 0 と読む。
        for (k, ck) in c.iter_mut().enumerate().take(ji + 1).skip(3) {
            *ck = if k <= 6 { hoc[blk][k - 3] } else { 0.0 };
        }
        // 式 38・39: c̃i,j = Σ_{k=1}^{J̃i} α(k) C̃i,k cos[π(k−1)(j−½)/J̃i]
        for j in 1..=ji {
            t[pos] = (1..=ji)
                .map(|k| {
                    alpha(k) * c[k] * (PI * (k - 1) as f32 * (j as f32 - 0.5) / ji as f32).cos()
                })
                .sum();
            pos += 1;
        }
    }
    debug_assert_eq!(pos, l + 1, "付属書 C のブロック長の合計が L でない");
    t
}

/// 式 28・39 の α。
fn alpha(k: usize) -> f32 {
    if k == 1 { 1.0 } else { 2.0 }
}

/// 式 46: 有声は exp(0.693 Λ̃l)、無声は 0.2046/√ω̃0 · exp(0.693 Λ̃l)（ω̃0 は rad/サンプル）。
/// 規格どおり 0.693 を使う（ln 2 = 0.693147… ではない）ので、有声の M̃l と 2^Λ̃l は相対で約 1.47e-4·|Λ̃l|
/// （|Λ̃l| ≤ 2 程度なら 3e-4 以下）ずれる。
fn linear_amplitudes(
    lambda: &[f32; MAX_L + 1],
    voiced: &[bool; MAX_L + 1],
    l: usize,
    w0: f32,
) -> [f32; MAX_L + 1] {
    linear_amplitudes_scaled(lambda, voiced, l, 0.2046 / w0.sqrt())
}

/// 式 46 の形で、無声の高調波の係数 `unvoiced` を呼び出し側が与える版（`ambeplus::params` と共有する）。
pub(crate) fn linear_amplitudes_scaled(
    lambda: &[f32; MAX_L + 1],
    voiced: &[bool; MAX_L + 1],
    l: usize,
    unvoiced: f32,
) -> [f32; MAX_L + 1] {
    let mut m = [0.0f32; MAX_L + 1];
    for idx in 1..=l {
        let e = (0.693 * lambda[idx]).exp();
        m[idx] = if voiced[idx] { e } else { unvoiced * e };
    }
    m
}
