//! 半速度（AMBE+2 3600x2450）のパラメータの量子化（BABA-1 §4.1〜4.3）。MBE パラメータ → 欄 b0..b8。
//!
//! 式番号は TIA-102.BABA-1（印刷 4〜9 ページ、PDF の版面で読んだ。PDF ページ = 印刷 + 11）。復号（`params`）の逆で、
//! 予測の記憶は**復号器が再構成した** γ̃(−1)・Λ̃l(−1)・L̃(−1) を使う（§4.3 の本文: 符号器は L̃ = L̂ として復号器を真似る）。
//! - b0 = 付属書 A で ω̂0 に最も近い ω0 の添字（§4.1。0..=119）。L̃ は付属書 A。
//! - b1 = 付属書 B の最初の 17 個 ν(n) のうち En = Σl |M̂l|² |v̂kl − νjl(n)|² が最小の n（式 4〜6、jl = ⌊16 l ω0/2π⌋）。
//! - Λ̂l = log2 M̂l + 0.5 log2 L̂（ṽl = 1）、log2 M̂l + 0.5 log2(ω̂0 L̂) + 2.289（それ以外）（式 8。ṽl は b1 から式 7 で作り直した値）。
//! - γ̂(0) = (1/L̂) Σ Λ̂l（式 9）、Δ̂γ = γ̂(0) − 0.5 γ̃(−1)（式 10）、b2 = 付属書 D で Δ̂γ に最も近い値の添字。
//! - T̂l = Λ̂l(0) − 0.65(1−δ̂l) Λ̃⌊k̂l⌋(−1) − 0.65 δ̂l Λ̃⌊k̂l⌋+1(−1) + (0.65/L̂) Σλ[…]（式 11〜15）。
//! - 4 ブロック（付属書 C）の DCT Ĉi,k（式 16）、PRBA R̂1..8（式 17〜24）、Ĝm（式 25）。
//!   b3 = 付属書 E で [Ĝ2, Ĝ3, Ĝ4] との二乗誤差が最小の添字、b4 = 付属書 F で [Ĝ5..Ĝ8] との二乗誤差が最小の添字（§4.3.1）。
//! - b5..b8 = 付属書 G の表で Ĥi,j = Ĉi,j+2（j ≤ Ĵi − 2）との二乗誤差が最小の添字。比べるのは最初の min(Ĵi − 2, 4) 要素。
//!   Ĵi ≤ 2 なら 0（§4.3.2）。
//!
//! # 規格の誤植・自由度と本実装の選択
//! - 式 5 の jl は印刷で l が抜けている（復号の `params` と同じく jl = ⌊16 l ω0/2π⌋ と読む）。ω0 は量子化した付属書 A の値を使う
//!   （復号器が ṽl を作るのと同じ添字にするため。規格は ω̂0 と書くが、式 7 の ṽl と揃えた）。
//! - 式 4 の v̂kl は帯の判定。渡された `p` の高調波ごとの判定（分析の格子なら帯の判定そのもの）を使う。
//! - §4.3.1 の「b4 … three element vector [Ĝ5, Ĝ6, Ĝ7, Ĝ8]」は four の誤植。§4.3.2 の「Annex F」（HOC の表）は付属書 G の誤植。
//! - 式 8 の ω̂0・L̂ は量子化した ω̃0・L̃ を使う（復号の式 46 が ω̃0 で戻すので、逆にするため）。
//! - log2 M̂l は 2^−3 で下を切る（`analysis::LOG2_FLOOR`）。
//! - 二乗誤差が同じ候補は小さい添字。

use super::VoiceFields;
use super::params::resample_previous;
use crate::analysis::log2_floor;
use crate::tables::halfrate::{
    DG, HOC_B5, HOC_B6, HOC_B7, HOC_B8, L_TABLE, LMPRBL, PRBA24, PRBA58, VUV, W0_TABLE,
};
use crate::types::{MAX_L, MbeParams};

const PI: f32 = core::f32::consts::PI;
const TAU: f32 = 2.0 * PI;
/// 音声の b0 の上限（表 4）。
const MAX_VOICE_B0: usize = 119;
/// 式 13 の予測係数。
const PREDICTION: f32 = 0.65;
/// b1 の探索に使う付属書 B の先頭の個数（§4.2「the first 17 vectors」）。
const VUV_SEARCH: usize = 17;

/// §4.1: 付属書 A で ω̂0 [rad/サンプル] に最も近い ω0 の添字（同じ距離は小さい添字）。
pub fn b0_of(w0: f32) -> u8 {
    let f = w0 / TAU;
    let mut best = 0;
    for (i, &v) in W0_TABLE.iter().enumerate().take(MAX_VOICE_B0 + 1) {
        if (v - f).abs() < (W0_TABLE[best] - f).abs() {
            best = i;
        }
    }
    best as u8
}

/// 付属書 A の L（b0 ≤ 119）。
pub fn l_of(b0: u8) -> usize {
    L_TABLE[(b0 as usize).min(MAX_VOICE_B0)] as usize
}

/// 付属書 A の ω0 [rad/サンプル]。
pub fn w0_of(b0: u8) -> f32 {
    TAU * W0_TABLE[(b0 as usize).min(MAX_VOICE_B0)]
}

/// 予測の記憶（復号器の γ̃(−1)・Λ̃l(−1)・L̃(−1)。初期値は BABA-1 の式 10 の下と式 15 の下: 0、1、15）。
#[derive(Clone, Copy, Debug)]
pub struct Memory {
    pub gamma: f32,
    pub lambda: [f32; MAX_L + 1],
    pub l: usize,
}

impl Default for Memory {
    fn default() -> Self {
        Self::new()
    }
}

impl Memory {
    pub fn new() -> Self {
        Self {
            gamma: 0.0,
            lambda: [1.0; MAX_L + 1],
            l: 15,
        }
    }

    /// 復号器が返した音声フレームのパラメータで記憶を更新する（`params::ParamDecoder::decode_voice` の値: `gamma` = γ̃(0)、`log2_m` = Λ̃l(0)）。
    pub fn update(&mut self, p: &MbeParams) {
        self.gamma = p.gamma;
        self.lambda = p.log2_m;
        self.l = p.l;
    }
}

/// 量子化の途中の値（解析・試験用）。
#[derive(Clone, Debug)]
pub struct Trace {
    /// Λ̂l（式 8、添字 1..=L）
    pub lambda: [f32; MAX_L + 1],
    /// γ̂(0)（式 9）
    pub gamma: f32,
    /// 予測残差 T̂l（添字 1..=L）
    pub t: [f32; MAX_L + 1],
    /// PRBA の変換 Ĝ1..Ĝ8（添字 1..=8）
    pub g: [f32; 9],
    /// HOC ベクトル Ĥi,1..4（量子化の前。Ĵi − 2 < 4 なら残りは 0）
    pub h: [[f32; 4]; 4],
}

/// 式 4〜6: 高調波ごとの判定と振幅 → b1（付属書 B の最初の 17 個から）。
pub fn b1_of(b0: u8, p: &MbeParams) -> u16 {
    let l = l_of(b0);
    let f0 = W0_TABLE[(b0 as usize).min(MAX_VOICE_B0)];
    let mut best = (f64::INFINITY, 0usize);
    for (n, nu) in VUV.iter().enumerate().take(VUV_SEARCH) {
        let mut e = 0.0f64;
        for idx in 1..=l {
            let j = (((idx as f32) * 16.0 * f0) as usize).min(7);
            if (nu[j] == 1) != p.voiced[idx] {
                e += (p.m[idx] as f64).powi(2);
            }
        }
        if e < best.0 {
            best = (e, n);
        }
    }
    best.1 as u16
}

/// 二乗誤差が最小の表の行（比べるのは先頭 `n` 要素）。
fn nearest_row<const W: usize>(table: &[[f32; W]], x: &[f32], n: usize) -> usize {
    let mut best = (f32::INFINITY, 0usize);
    for (i, row) in table.iter().enumerate() {
        let e: f32 = (0..n).map(|j| (x[j] - row[j]).powi(2)).sum();
        if e < best.0 {
            best = (e, i);
        }
    }
    best.1
}

/// 式 4〜25・§4.3.1〜4.3.2: `p`（本数 `p.l` = b0 の L̃、ω0 は付属書 A の値）と記憶 → 欄 b0..b8。
#[allow(clippy::needless_range_loop)] // 式の添字 l のまま書く
pub fn quantize(b0: u8, p: &MbeParams, mem: &Memory) -> (VoiceFields, Trace) {
    let b0 = (b0 as usize).min(MAX_VOICE_B0) as u8;
    let l = l_of(b0);
    assert_eq!(
        p.l, l,
        "p の本数が b0 の L̃ と違う（analysis::resample で格子を写す）"
    );
    let f0 = W0_TABLE[b0 as usize];
    let w0 = TAU * f0;
    let mut b = [0u16; 9];
    b[0] = b0 as u16;
    b[1] = b1_of(b0, p);

    // 式 7 で作り直した ṽl と式 8
    let nu = &VUV[b[1] as usize];
    let lf = l as f32;
    let mut lambda = [0.0f32; MAX_L + 1];
    for idx in 1..=l {
        let j = (((idx as f32) * 16.0 * f0) as usize).min(7);
        let lg = log2_floor(p.m[idx]);
        lambda[idx] = if nu[j] == 1 {
            lg + 0.5 * lf.log2()
        } else {
            lg + 0.5 * (w0 * lf).log2() + 2.289
        };
    }
    // 式 9・10
    let gamma = lambda[1..=l].iter().sum::<f32>() / lf;
    let dg = gamma - 0.5 * mem.gamma;
    let mut bi = 0;
    for (i, &v) in DG.iter().enumerate() {
        if (v - dg).abs() < (DG[bi] - dg).abs() {
            bi = i;
        }
    }
    b[2] = bi as u16;

    // 式 11〜15
    let pred = resample_previous(&mem.lambda, mem.l, l);
    let pred_mean = PREDICTION * pred[1..=l].iter().sum::<f32>() / lf;
    let mut t = [0.0f32; MAX_L + 1];
    for idx in 1..=l {
        t[idx] = lambda[idx] - PREDICTION * pred[idx] + pred_mean;
    }

    // 式 16: 4 ブロックの DCT
    let lens = &LMPRBL[l];
    let mut c = [[0.0f32; 18]; 4];
    let mut pos = 1;
    for (i, ci) in c.iter_mut().enumerate() {
        let ji = lens[i] as usize;
        for (k, ck) in ci.iter_mut().enumerate().take(ji + 1).skip(1) {
            let s: f32 = (1..=ji)
                .map(|j| {
                    t[pos + j - 1] * (PI * (k - 1) as f32 * (j as f32 - 0.5) / ji as f32).cos()
                })
                .sum();
            *ck = s / ji as f32;
        }
        pos += ji;
    }
    debug_assert_eq!(pos, l + 1, "付属書 C のブロック長の合計が L でない");

    // 式 17〜24
    let s2 = core::f32::consts::SQRT_2;
    let mut r = [0.0f32; 9];
    for i in 0..4 {
        r[2 * i + 1] = c[i][1] + s2 * c[i][2];
        r[2 * i + 2] = c[i][1] - s2 * c[i][2];
    }
    // 式 25
    let mut g = [0.0f32; 9];
    for (m, gm) in g.iter_mut().enumerate().skip(1) {
        let s: f32 = (1..=8)
            .map(|i| r[i] * (PI * (m - 1) as f32 * (i as f32 - 0.5) / 8.0).cos())
            .sum();
        *gm = s / 8.0;
    }
    // §4.3.1
    b[3] = nearest_row(&PRBA24, &g[2..5], 3) as u16;
    b[4] = nearest_row(&PRBA58, &g[5..9], 4) as u16;

    // §4.3.2
    let mut h = [[0.0f32; 4]; 4];
    for i in 0..4 {
        let ji = lens[i] as usize;
        if ji <= 2 {
            b[5 + i] = 0;
            continue;
        }
        let n = (ji - 2).min(4);
        for j in 0..n {
            h[i][j] = c[i][j + 3];
        }
        b[5 + i] = match i {
            0 => nearest_row(&HOC_B5, &h[0], n),
            1 => nearest_row(&HOC_B6, &h[1], n),
            2 => nearest_row(&HOC_B7, &h[2], n),
            _ => nearest_row(&HOC_B8, &h[3], n),
        } as u16;
    }

    (
        VoiceFields { b },
        Trace {
            lambda,
            gamma,
            t,
            g,
            h,
        },
    )
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn b0_of_table_value_is_itself() {
        for b0 in 0..=119u8 {
            assert_eq!(b0_of(w0_of(b0)), b0);
        }
    }
}
