//! 全速度（IMBE）のパラメータの量子化（BABA §6.1〜6.3、§6.5）。MBE パラメータ → 欄 b0..b_{L+2}。
//!
//! 式番号は TIA-102.BABA（印刷 23〜31・36 ページ、PDF の版面で読んだ）。復号（`params`）の逆で、
//! 予測の記憶は**復号器が再構成した** log2 M̃l(−1)・L̃(−1) を使う（§6.3 の末尾: 符号器は L̃ = L̂ として復号器を真似る）。
//! - b0 = ⌊4π/ω̂0 − 39⌋（式 45、0..=207 に収める）。L̃ は b0 から式 46・47（`frame::l_from_b0`）。
//! - b1 = Σ v̂k 2^(K̂−k)（式 49）。
//! - T̂l = log2 M̂l − ρ(1−δ̂l) log2 M̃⌊k̂l⌋(−1) − ρ δ̂l log2 M̃⌊k̂l⌋+1(−1) + (ρ/L̂) Σλ[…]（式 52〜57、ρ は式 55）。
//! - 6 ブロック（付属書 J）に分けて Ĉi,k = (1/Ĵi) Σj ĉi,j cos[π(k−1)(j−½)/Ĵi]（式 60）。R̂i = Ĉi,1。
//! - Ĝm = (1/6) Σi R̂i cos[π(m−1)(i−½)/6]（式 61）。b2 = 付属書 E の最も近い値の添字。b3..b7 は式 62（B̂m・Δ̂m は付属書 F）。
//! - b8..b_{L+1} は Ĉ1,2..Ĉ1,Ĵ1, …, Ĉ6,2..Ĉ6,Ĵ6 を式 63（ビット数は付属書 G、刻みは表 3 × 表 4）。
//! - b_{L+2} は交互の同期ビット（式 80、初期化後の最初のフレームは 0）。
//!
//! # 規格の誤植・自由度と本実装の選択
//! - 式 64 の m = 6 + k + Σ_{n<i} Ĵn は、ブロックごとの高次係数が Ĵn − 1 個なので m = 6 + k + Σ_{n<i} (Ĵn − 1) と読む
//!   （i = 1 では一致。§6.3.2 の本文「[b̂8, …, b̂_{L̂+1}] が [Ĉ1,2, …, Ĉ6,Ĵ6] に順に対応する」と復号の §6.4.2 に合わせた）。
//! - 量子化した ω̃0 で L̃ ≠ L̂ になる場合は規格に書かれていない。符号器（`encoder`）は分析の値を ω̃0・L̃ の格子へ写してから
//!   ここへ渡す（`analysis::resample`）。この関数は渡された `p` の本数 `p.l` が b0 の L̃ と同じであることを求める。
//! - 帯の判定 v̂k は、渡された高調波ごとの判定から、帯の中の有声の高調波の M̂l² の和が無声の和以上なら有声とする
//!   （分析の格子のままなら帯の判定そのもの。格子を写したときだけ効く。本実装の選択）。
//! - log2 M̂l は 2^−3 で下を切る（`analysis::LOG2_FLOOR`）。

use super::frame::{k_from_l, l_from_b0};
use super::params::predict;
use super::{L_MIN, MAX_FIELDS, MAX_VOICE_B0, VoiceFields};
use crate::analysis::log2_floor;
use crate::tables::imbe::{
    BLOCK_LEN, GAIN_BITS, GAIN_LEVELS, GAIN_STEP, HOC_BITS, HOC_SD, HOC_STEP,
};
use crate::types::{MAX_L, MbeParams};

const PI: f32 = core::f32::consts::PI;

/// 式 45: b̂0 = ⌊4π/ω̂0 − 39⌋（0..=207）。
pub fn b0_of(w0: f32) -> u8 {
    let v = (4.0 * PI as f64 / w0 as f64 - 39.0).floor();
    v.clamp(0.0, MAX_VOICE_B0 as f64) as u8
}

/// 式 62・63 の一様量子化: B = 0 なら 0、⌊x/Δ⌋ が −2^(B−1) 未満なら 0、2^(B−1) 以上なら 2^B − 1、それ以外は ⌊x/Δ⌋ + 2^(B−1)。
pub fn uniform(x: f32, bits: u8, step: f32) -> u16 {
    if bits == 0 {
        return 0;
    }
    let half = 1i64 << (bits - 1);
    let q = (x as f64 / step as f64).floor() as i64;
    if q < -half {
        0
    } else if q >= half {
        ((1i64 << bits) - 1) as u16
    } else {
        (q + half) as u16
    }
}

/// 高調波ごとの判定 → 帯の判定 → b1（式 49）。帯 k は高調波 3k−2..3k（κl = ⌊(l+2)/3⌋、l > 36 は 12。式 50）。
#[allow(clippy::manual_div_ceil)]
pub fn b1_of(p: &MbeParams, l: usize) -> u16 {
    let k = k_from_l(l);
    let mut ev = [0.0f64; 13];
    let mut eu = [0.0f64; 13];
    for idx in 1..=l {
        let kappa = if idx <= 36 { (idx + 2) / 3 } else { 12 };
        let e = (p.m[idx] as f64).powi(2);
        if p.voiced[idx] {
            ev[kappa] += e;
        } else {
            eu[kappa] += e;
        }
    }
    let mut b1 = 0u16;
    for kk in 1..=k {
        let v = if ev[kk] + eu[kk] > 0.0 {
            ev[kk] >= eu[kk]
        } else {
            any_voiced(p, l, kk)
        };
        if v {
            b1 |= 1 << (k - kk);
        }
    }
    b1
}

/// 帯 kk の振幅がすべて 0 のときの判定（高調波の判定の多数決）。
#[allow(clippy::manual_div_ceil)]
fn any_voiced(p: &MbeParams, l: usize, kk: usize) -> bool {
    let (mut v, mut n) = (0, 0);
    for idx in 1..=l {
        let kappa = if idx <= 36 { (idx + 2) / 3 } else { 12 };
        if kappa == kk {
            n += 1;
            if p.voiced[idx] {
                v += 1;
            }
        }
    }
    2 * v >= n && n > 0
}

/// 量子化の途中の値（解析・試験用）。
#[derive(Clone, Debug)]
pub struct Trace {
    /// 予測残差 T̂l（添字 1..=L）
    pub t: [f32; MAX_L + 1],
    /// 変換した利得ベクトル Ĝ1..Ĝ6（添字 1..=6）
    pub g: [f32; 7],
    /// 高次の DCT 係数 Ĉi,k（量子化の前、b8.. の順）
    pub hoc: Vec<f32>,
}

/// 式 52〜63・80: `p`（本数 `p.l` = b0 の L̃）と前フレームの記憶 → 欄。`sync` は b_{L+2}。
pub fn quantize(
    b0: u8,
    p: &MbeParams,
    log2_prev: &[f32; MAX_L + 1],
    l_prev: usize,
    sync: bool,
) -> (VoiceFields, Trace) {
    let b0 = b0.min(MAX_VOICE_B0);
    let l = l_from_b0(b0);
    assert_eq!(
        p.l, l,
        "p の本数が b0 の L̃ と違う（analysis::resample で格子を写す）"
    );
    let row = l - L_MIN;
    let mut b = [0u16; MAX_FIELDS];
    b[0] = b0 as u16;
    b[1] = b1_of(p, l);

    // 式 52〜57: 予測残差。predict(0, …) = ρ·予測 − 平均 なので T̂ = log2 M̂ − predict(0, …)
    let pred = predict(&[0.0; MAX_L + 1], l, log2_prev, l_prev);
    let mut t = [0.0f32; MAX_L + 1];
    for idx in 1..=l {
        t[idx] = log2_floor(p.m[idx]) - pred[idx];
    }

    // 式 60: ブロックごとの DCT
    let mut c = [[0.0f32; 11]; 7];
    let mut pos = 1;
    for (i, ci) in c.iter_mut().enumerate().skip(1) {
        let ji = BLOCK_LEN[row][i - 1] as usize;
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
    debug_assert_eq!(pos, l + 1);

    // 式 61・62: 利得ベクトル
    let mut g = [0.0f32; 7];
    for (m, gm) in g.iter_mut().enumerate().skip(1) {
        let s: f32 = (1..=6)
            .map(|i| c[i][1] * (PI * (m - 1) as f32 * (i as f32 - 0.5) / 6.0).cos())
            .sum();
        *gm = s / 6.0;
    }
    b[2] = nearest(&GAIN_LEVELS, g[1]) as u16;
    for m in 2..=6 {
        b[m + 1] = uniform(g[m], GAIN_BITS[row][m - 2], GAIN_STEP[row][m - 2]);
    }

    // 式 63: 高次の DCT 係数（b8 から順に Ĉ1,2..Ĉ1,Ĵ1, …）
    let mut hoc = Vec::with_capacity(l - 6);
    let mut m = 8;
    for (i, ci) in c.iter().enumerate().skip(1) {
        let ji = BLOCK_LEN[row][i - 1] as usize;
        for (k, &ck) in ci.iter().enumerate().take(ji + 1).skip(2) {
            let bits = HOC_BITS[row][m - 8];
            let step = if bits == 0 {
                0.0
            } else {
                HOC_STEP[bits as usize - 1] * HOC_SD[k - 2]
            };
            b[m] = uniform(ck, bits, step);
            hoc.push(ck);
            m += 1;
        }
    }
    debug_assert_eq!(m, l + 2);
    b[l + 2] = sync as u16;
    (VoiceFields { l: l as u8, b }, Trace { t, g, hoc })
}

/// `levels` の中で `x` に最も近い値の添字（同じ距離は小さい添字）。
fn nearest(levels: &[f32], x: f32) -> usize {
    let mut best = 0;
    for (i, &v) in levels.iter().enumerate() {
        if (v - x).abs() < (levels[best] - x).abs() {
            best = i;
        }
    }
    best
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn b0_inverts_the_decoder_formula() {
        // ω̃0 = 4π/(b0 + 39.5) は区間 [4π/(b0+40), 4π/(b0+39)) の中なので b0 に戻る
        for b0 in 0..=207u8 {
            let w = super::super::frame::w0_from_b0(b0);
            assert_eq!(b0_of(w), b0);
        }
    }

    #[test]
    fn uniform_inverts_dequantization() {
        // Δ(b − 2^(B−1) + .5) を量子化し直すと b
        for bits in 1..=10u8 {
            let step = 0.1;
            for bq in 0..(1u16 << bits) {
                let x = step * (bq as f32 - (1u32 << (bits - 1)) as f32 + 0.5);
                assert_eq!(uniform(x, bits, step), bq);
            }
        }
    }
}
