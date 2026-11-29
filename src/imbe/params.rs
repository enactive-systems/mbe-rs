//! 欄 b0..b_{L+1} → MBE パラメータ（BABA §6.1 基本周波数、§6.2 有声/無声、§6.4 スペクトル振幅）。
//!
//! 式番号はすべて TIA-102.BABA のもの（印刷 24〜35 ページ。式は PDF の版面で読んだ）。
//! - ω̃0 = 4π/(b̃0 + 39.5)（式 46）、L̃（式 47）、K̃（式 48）は `frame`。
//! - ṽl = ⌊b̃1/2^(K̃−κl)⌋ − 2⌊b̃1/2^(K̃+1−κl)⌋（式 51）＝ b̃1 のビット K̃ − κl、κl = ⌊(l+2)/3⌋（l ≤ 36）・12（l > 36）（式 50）。
//! - G̃1 = 付属書 E[b̃2]、G̃m = Δ̃m (b̃_{m+1} − 2^(B̃m−1) + .5)（B̃m = 0 なら 0。m = 2..6、式 68。B̃m・Δ̃m は付属書 F）。
//! - R̃i = Σ_{m=1}^{6} α(m) G̃m cos[π(m−1)(i−½)/6]（式 69・70、α(1) = 1・α(m>1) = 2）、C̃i,1 = R̃i（式 67）。
//! - C̃i,k = Δ̃m (b̃m − 2^(B̃m−1) + .5)（B̃m = 0 なら 0、式 71）。b̃8.. の順は [C̃1,2..C̃1,J̃1, …, C̃6,2..C̃6,J̃6]（§6.4.2）、
//!   ビット数は付属書 G、刻みは表 3（ビット数ごと）× 表 4（k ごとの標準偏差）（§6.3.2 の例: 4 ビット・C̃i,3 なら .40 × .241）。
//! - c̃i,j = Σ_{k=1}^{J̃i} α(k) C̃i,k cos[π(k−1)(j−½)/J̃i]（式 73・74）、T̃l はブロックを順に並べたもの。J̃i は付属書 J。
//! - log2 M̃l(0) = T̃l + ρ(1−δ̃l) log2 M̃⌊k̃l⌋(−1) + ρ δ̃l log2 M̃⌊k̃l⌋+1(−1) − (ρ/L̃(0)) Σλ[(1−δ̃λ) log2 M̃⌊k̃λ⌋(−1) + δ̃λ log2 M̃⌊k̃λ⌋+1(−1)]
//!   （式 75〜77、k̃l = L̃(−1)/L̃(0)·l、δ̃l = k̃l − ⌊k̃l⌋）。ρ は式 55（.4 / .03 L̃(0) − .05 / .7）。
//!   端は式 78・79: M̃0(−1) = 1（log2 = 0）、l > L̃(−1) は M̃_{L̃(−1)}(−1)。初期値は M̃l(−1) = 1、L̃(−1) = 30（§6.4 末尾、付属書 A）。
//! - M̃l = 2^(log2 M̃l)（§6.4 末尾「log2 の逆」）。全速度では無声の高調波に係数を掛けない（`synth` の doc）。
//!
//! 半速度（BABA-1）との違い（同じ形の式でも流用しない所）:
//! - 予測の端: 全速度は M̃0(−1) = 1（log2 = 0、式 78）。半速度は Λ̃0(−1) = Λ̃1(−1)（BABA-1 式 44）。
//! - 予測係数 ρ は L̃(0) に依る（式 55）。半速度は 0.65 固定。
//! - 全速度の式 77 には利得の項 Γ̃ が無い（利得は T̃l の DC＝G̃1 に含まれる）。
//! - DCT のブロックは 6 本（半速度は 4 本）、ブロックの最初の係数は 6 点の逆 DCT（式 69）から。
//!
//! `MbeParams::gamma` には G̃1（付属書 E の値＝予測残差の平均。式 61 の Ĝ1 = (1/6) Σ R̂i）を入れる（解析用。合成には使わない）。

use super::frame::{k_from_l, w0_from_b0};
use super::{L_MIN, VoiceFields};
use crate::tables::imbe::{
    BLOCK_LEN, GAIN_BITS, GAIN_LEVELS, GAIN_STEP, HOC_BITS, HOC_SD, HOC_STEP,
};
use crate::types::{MAX_L, MbeParams, ParamKind};

const PI: f32 = core::f32::consts::PI;

/// 予測の記憶の初期値（§6.4 末尾、付属書 A: M̃l(−1) = 1 ⟹ log2 = 0、L̃(−1) = 30）。
pub const INITIAL_L: usize = 30;

/// 式 55 の予測係数 ρ。
pub fn rho(l: usize) -> f32 {
    if l <= 15 {
        0.4
    } else if l <= 24 {
        0.03 * l as f32 - 0.05
    } else {
        0.7
    }
}

/// 式 50・51: b̃1 → ṽl（添字 1..=l）。
#[allow(clippy::manual_div_ceil)] // 規格の書き方 ⌊(l+2)/3⌋ のまま
pub fn voicing(b1: u16, l: usize) -> [bool; MAX_L + 1] {
    let k = k_from_l(l);
    let mut v = [false; MAX_L + 1];
    for (idx, vl) in v.iter_mut().enumerate().take(l + 1).skip(1) {
        let kappa = if idx <= 36 { (idx + 2) / 3 } else { 12 };
        *vl = (b1 >> (k - kappa)) & 1 == 1;
    }
    v
}

/// 一様量子化の復元 Δ (b − 2^(B−1) + .5)（式 68・71、B = 0 なら 0）。
fn dequant(b: u16, bits: u8, step: f32) -> f32 {
    if bits == 0 {
        0.0
    } else {
        step * (b as f32 - (1u32 << (bits - 1)) as f32 + 0.5)
    }
}

/// 式 70・74 の α。
fn alpha(k: usize) -> f32 {
    if k == 1 { 1.0 } else { 2.0 }
}

/// 式 67〜74: 欄 → 予測残差 T̃l（添字 1..=l）と G̃1。
pub fn residuals(f: &VoiceFields) -> ([f32; MAX_L + 1], f32) {
    let l = f.l as usize;
    let row = l - L_MIN;
    // 式 68
    let mut g = [0.0f32; 7];
    g[1] = GAIN_LEVELS[(f.b[2] & 0x3f) as usize];
    for m in 2..=6 {
        g[m] = dequant(f.b[m + 1], GAIN_BITS[row][m - 2], GAIN_STEP[row][m - 2]);
    }
    // 式 69
    let mut r = [0.0f32; 7];
    for (i, ri) in r.iter_mut().enumerate().skip(1) {
        *ri = (1..=6)
            .map(|m| alpha(m) * g[m] * (PI * (m - 1) as f32 * (i as f32 - 0.5) / 6.0).cos())
            .sum();
    }
    // 式 67・71〜74
    let mut t = [0.0f32; MAX_L + 1];
    let mut pos = 1;
    let mut m = 8;
    for i in 1..=6 {
        let ji = BLOCK_LEN[row][i - 1] as usize;
        let mut c = [0.0f32; 11];
        c[1] = r[i];
        for (k, ck) in c.iter_mut().enumerate().take(ji + 1).skip(2) {
            let bits = HOC_BITS[row][m - 8];
            let step = if bits == 0 {
                0.0
            } else {
                HOC_STEP[bits as usize - 1] * HOC_SD[k - 2]
            };
            *ck = dequant(f.b[m], bits, step);
            m += 1;
        }
        for j in 1..=ji {
            t[pos] = (1..=ji)
                .map(|k| {
                    alpha(k) * c[k] * (PI * (k - 1) as f32 * (j as f32 - 0.5) / ji as f32).cos()
                })
                .sum();
            pos += 1;
        }
    }
    debug_assert_eq!(pos, l + 1, "付属書 J のブロック長の合計が L でない");
    debug_assert_eq!(m, l + 2, "付属書 G の欄の数が L − 6 でない");
    (t, g[1])
}

/// 式 75〜79: T̃l と前フレームの記憶 log2 M̃l(−1)（添字 1..=l_prev）から log2 M̃l(0)（添字 1..=l）。
pub fn predict(
    t: &[f32; MAX_L + 1],
    l: usize,
    log2_prev: &[f32; MAX_L + 1],
    l_prev: usize,
) -> [f32; MAX_L + 1] {
    // 式 78・79
    let prev = |i: usize| -> f32 {
        if i == 0 {
            0.0
        } else if i > l_prev {
            log2_prev[l_prev]
        } else {
            log2_prev[i]
        }
    };
    let rho = rho(l);
    let mut pred = [0.0f32; MAX_L + 1];
    let mut sum = 0.0f32;
    for (idx, p) in pred.iter_mut().enumerate().take(l + 1).skip(1) {
        // 式 75・76。整数の積を先に取り、割り切れるときに誤差を出さない
        let k = (l_prev * idx) as f32 / l as f32;
        let kf = k.floor();
        let d = k - kf;
        let ki = kf as usize;
        *p = (1.0 - d) * prev(ki) + d * prev(ki + 1);
        sum += *p;
    }
    let mean = rho * sum / l as f32;
    let mut out = [0.0f32; MAX_L + 1];
    for idx in 1..=l {
        out[idx] = t[idx] + rho * pred[idx] - mean;
    }
    out
}

/// 全速度のパラメータの復号器。予測の記憶（log2 M̃l(−1)、L̃(−1)）を持つ。
#[derive(Clone, Debug)]
pub struct ParamDecoder {
    log2_prev: [f32; MAX_L + 1],
    l_prev: usize,
}

impl Default for ParamDecoder {
    fn default() -> Self {
        Self::new()
    }
}

impl ParamDecoder {
    /// 初期値: log2 M̃l(−1) = 0（M̃l(−1) = 1）、L̃(−1) = 30（§6.4 末尾、付属書 A）。
    pub fn new() -> Self {
        Self {
            log2_prev: [0.0; MAX_L + 1],
            l_prev: INITIAL_L,
        }
    }

    /// 予測の記憶（log2 M̃l(−1) と L̃(−1)）。
    pub fn memory(&self) -> (&[f32; MAX_L + 1], usize) {
        (&self.log2_prev, self.l_prev)
    }

    /// 音声フレームを復号し、予測の記憶を更新する。`m` は強調の前の M̃l（式 77 の逆 log2）。
    /// 繰り返し（§7.7）のフレームでは呼ばない（式 103: M̃l(0) = M̃l(−1)、記憶は変わらない）。
    pub fn decode_voice(&mut self, f: &VoiceFields) -> MbeParams {
        let p = self.peek_voice(f);
        self.log2_prev = p.log2_m;
        self.l_prev = p.l;
        p
    }

    /// 記憶を変えずに音声フレームを復号する（解析用）。
    pub fn peek_voice(&self, f: &VoiceFields) -> MbeParams {
        let b0 = f.b[0] as u8;
        let l = f.l as usize;
        let w0 = w0_from_b0(b0);
        let voiced = voicing(f.b[1], l);
        let (t, g1) = residuals(f);
        let log2_m = predict(&t, l, &self.log2_prev, self.l_prev);
        let mut m = [0.0f32; MAX_L + 1];
        for idx in 1..=l {
            m[idx] = log2_m[idx].exp2();
        }
        MbeParams {
            kind: ParamKind::Voice,
            w0,
            l,
            voiced,
            log2_m,
            m,
            gamma: g1,
        }
    }
}
