//! 全速度のチャネル符号（BABA §7.3 誤り訂正符号、§7.4 PN 変調、§7.5 インタリーブ）。
//!
//! 出自（ページは印刷のページ。PDF のページは +16）:
//! - 符号ベクトル（§7.3 式 81〜83、42〜43 ページ）: ν̂i = ûi·gG（i = 0..3）、ν̂i = ûi·gH（i = 4..6）、ν̂7 = û7。
//!   gG は BABA-1 §5.2 の G23,12 と 12 行すべて同じ（PDF の版面で照合）なので `crate::fec::golay` をそのまま使う。
//!   gH は 43 ページの 11×15 の行列で、左 11 列が単位行列、右 4 列がパリティ。[`HAMMING_PARITY_ROWS`] はその右 4 列の転記。
//! - 変調ベクトル（§7.4 式 84〜94、43〜44 ページ）: pr(0) = 16·û0、pr(n) = 173·pr(n−1) + 13849 mod 65536（n = 1..114）、
//!   m̂1 = ⌊pr(1..23)/32768⌋、m̂2 = pr(24..46)、m̂3 = pr(47..69)、m̂4 = pr(70..84)、m̂5 = pr(85..99)、m̂6 = pr(100..114)、
//!   m̂0 = m̂7 = 0。各ベクトルの左端（MSB）が番号の小さい pr。ĉi = ν̂i + m̂i。
//! - 復号は §7.4 の末尾の記述どおり: c̃0 を Golay で直して ũ0 を得て、m̂1..m̂6 を作り直して外し、残りを直す。
//!   §7 の前書き（37 ページ）が「Golay は 3 誤り、Hamming は 1 誤りまで必ず直す」と求めるので、どちらも完全符号として
//!   全シンドロームを訂正する。軟判定は「任意で使ってよい」（同ページ）。
//! - インタリーブ（§7.5 と付属書 H、45 ページと 94 ページ）: 144 ビット = 72 ダイビット。[`ANNEX_H`] は付属書 H の転記で、
//!   シンボル s の「Bit 1」「Bit 0」がどの cj(n) か。送る順は §7.5 と §10 の末尾（「t1 を最初に t144 を最後に」）から
//!   シンボル 0 の Bit 1、Bit 0、シンボル 1 の Bit 1 … と読む（本実装の読み。blip25 の `interleave` と全ビット一致を試験で確かめた）。
//!   転記は試験で検算する: 144 ビットの置換であること、同じ符号ベクトルのビットの間隔が最小 3 シンボル（§7.5 の記述）であること、
//!   規格の抜き出しテキストとの一致（ignore の試験）。
//!
//! ε（[`FecResult::errors`]、§7.6）= 各符号ベクトルで誤り訂正が受信した硬判定から変えたビット数。
//!
//! 向き: 各語は u32/u16 の下位に右詰めし、MSB が「左端」＝ビット N−1（§7.1 の取り決め）。

use super::{C_WIDTHS, FRAME_BITS, FecResult, U_WIDTHS};
use crate::fec::golay::{golay23_decode, golay23_decode_soft, golay23_encode};

/// gH（§7.3、43 ページ）のパリティ部（右 4 列）。添字 0 が 1 行目（データの MSB = ビット 10）、各値の MSB が左の列。
pub const HAMMING_PARITY_ROWS: [u8; 11] = [
    0b1111, 0b1110, 0b1101, 0b1100, 0b1011, 0b1010, 0b1001, 0b0111, 0b0110, 0b0101, 0b0011,
];

/// 付属書 H: シンボル s（0..72）の [Bit 1, Bit 0] = (符号ベクトルの番号 j, ビット番号 n) で cj(n)。
#[rustfmt::skip]
pub const ANNEX_H: [[(u8, u8); 2]; 72] = [
    [(0, 22), (1, 21)], [(2, 20), (3, 19)], [(4, 10), (5, 1)], [(1, 20), (0, 21)],
    [(3, 18), (2, 19)], [(5, 0), (4, 9)], [(0, 20), (1, 19)], [(2, 18), (3, 17)],
    [(4, 8), (6, 14)], [(1, 18), (0, 19)], [(3, 16), (2, 17)], [(6, 13), (4, 7)],
    [(0, 18), (1, 17)], [(2, 16), (3, 15)], [(4, 6), (6, 12)], [(1, 16), (0, 17)],
    [(3, 14), (2, 15)], [(6, 11), (4, 5)], [(0, 16), (1, 15)], [(2, 14), (3, 13)],
    [(4, 4), (6, 10)], [(1, 14), (0, 15)], [(3, 12), (2, 13)], [(6, 9), (4, 3)],
    [(0, 14), (1, 13)], [(2, 12), (3, 11)], [(4, 2), (6, 8)], [(1, 12), (0, 13)],
    [(3, 10), (2, 11)], [(6, 7), (4, 1)], [(0, 12), (1, 11)], [(2, 10), (3, 9)],
    [(4, 0), (6, 6)], [(1, 10), (0, 11)], [(3, 8), (2, 9)], [(6, 5), (5, 14)],
    [(0, 10), (1, 9)], [(2, 8), (3, 7)], [(5, 13), (6, 4)], [(1, 8), (0, 9)],
    [(3, 6), (2, 7)], [(6, 3), (5, 12)], [(0, 8), (1, 7)], [(2, 6), (3, 5)],
    [(5, 11), (6, 2)], [(1, 6), (0, 7)], [(3, 4), (2, 5)], [(6, 1), (5, 10)],
    [(0, 6), (1, 5)], [(2, 4), (3, 3)], [(5, 9), (6, 0)], [(1, 4), (0, 5)],
    [(3, 2), (2, 3)], [(7, 6), (5, 8)], [(0, 4), (1, 3)], [(2, 2), (3, 1)],
    [(5, 7), (7, 5)], [(1, 2), (0, 3)], [(3, 0), (2, 1)], [(7, 4), (5, 6)],
    [(0, 2), (1, 1)], [(2, 0), (4, 14)], [(5, 5), (7, 3)], [(1, 0), (0, 1)],
    [(4, 13), (3, 22)], [(7, 2), (5, 4)], [(0, 0), (2, 22)], [(3, 21), (4, 12)],
    [(5, 3), (7, 1)], [(2, 21), (1, 22)], [(4, 11), (3, 20)], [(7, 0), (5, 2)],
];

/// フレームのビット t（0..144、送る順）が (符号ベクトルの番号, ビット番号) のどれか。
pub fn channel_bit_position(t: usize) -> (usize, usize) {
    let (j, n) = ANNEX_H[t / 2][t % 2];
    (j as usize, n as usize)
}

/// 符号ベクトル c0..c7 → 144 ビット（送る順、各要素 0/1）。
pub fn interleave(c: &[u32; 8]) -> [u8; FRAME_BITS] {
    core::array::from_fn(|t| {
        let (j, n) = channel_bit_position(t);
        ((c[j] >> n) & 1) as u8
    })
}

/// 144 ビット（送る順、各要素の最下位ビットを使う）→ 符号ベクトル c̃0..c̃7。
pub fn deinterleave(bits: &[u8; FRAME_BITS]) -> [u32; 8] {
    let mut c = [0u32; 8];
    for (t, &b) in bits.iter().enumerate() {
        let (j, n) = channel_bit_position(t);
        c[j] |= u32::from(b & 1) << n;
    }
    c
}

/// 72 ダイビット（各要素 0..=3、ビット 1 が先に送る方）→ 144 ビット（送る順）。
pub fn dibits_to_bits(d: &[u8; 72]) -> [u8; FRAME_BITS] {
    core::array::from_fn(|t| (d[t / 2] >> (1 - t % 2)) & 1)
}

/// 144 ビット（送る順）→ 72 ダイビット。
pub fn bits_to_dibits(b: &[u8; FRAME_BITS]) -> [u8; 72] {
    core::array::from_fn(|s| ((b[2 * s] & 1) << 1) | (b[2 * s + 1] & 1))
}

/// û0 から作る変調ベクトル m̂0..m̂7（式 84〜93）。各ベクトルは下位詰めで MSB が左端。
pub fn modulation_masks(u0: u16) -> [u32; 8] {
    let mut pr = 16 * u32::from(u0 & 0xfff);
    let mut m = [0u32; 8];
    for (i, mi) in m.iter_mut().enumerate().take(7).skip(1) {
        for _ in 0..C_WIDTHS[i] {
            pr = (173 * pr + 13849) % 65536;
            *mi = (*mi << 1) | (pr / 32768);
        }
    }
    m
}

/// Hamming(15,11) のパリティ（4 ビット）。
fn hamming_parity(data: u16) -> u8 {
    let mut p = 0u8;
    for (r, &row) in HAMMING_PARITY_ROWS.iter().enumerate() {
        if (data >> (10 - r)) & 1 == 1 {
            p ^= row;
        }
    }
    p
}

/// 11 ビットのデータ → 15 ビットの符号語（データが上位、パリティが下位 4 ビット）。
pub fn hamming15_encode(data: u16) -> u16 {
    let d = data & 0x7ff;
    (d << 4) | u16::from(hamming_parity(d))
}

/// シンドローム（4 ビット）→ 1 ビットの誤りパターン（15 ビット）。gH のパリティの行は重さ 2 以上の 4 ビットの値 11 個すべてで、
/// 重さ 1 の 4 個（パリティ部の誤り）と合わせて 0 以外の 15 個のシンドロームが一対一に対応する（完全符号）。
const HAMMING_SYNDROME: [u16; 16] = build_hamming_syndrome();

const fn build_hamming_syndrome() -> [u16; 16] {
    let mut t = [0u16; 16];
    let mut r = 0;
    while r < 11 {
        t[HAMMING_PARITY_ROWS[r] as usize] = 1 << (14 - r);
        r += 1;
    }
    let mut k = 0;
    while k < 4 {
        t[1 << k] = 1 << k;
        k += 1;
    }
    t
}

/// 15 ビットの語を復号する。戻り値は (訂正後のデータ, 訂正したビット数 0..=1)。
pub fn hamming15_decode(word: u16) -> (u16, u8) {
    let w = word & 0x7fff;
    let s = hamming_parity(w >> 4) ^ (w & 0xf) as u8;
    let e = HAMMING_SYNDROME[s as usize];
    ((w ^ e) >> 4, e.count_ones() as u8)
}

/// Hamming(15,11) の符号語 2048 個（添字がデータ）。
static HAMMING_CODEWORDS: [u16; 2048] = build_hamming_codewords();

const fn build_hamming_codewords() -> [u16; 2048] {
    let mut t = [0u16; 2048];
    let mut d = 0;
    while d < 2048 {
        let mut p = 0u8;
        let mut r = 0;
        while r < 11 {
            if (d >> (10 - r)) & 1 == 1 {
                p ^= HAMMING_PARITY_ROWS[r];
            }
            r += 1;
        }
        t[d] = ((d as u16) << 4) | p as u16;
        d += 1;
    }
    t
}

/// Hamming(15,11) の軟判定復号（最尤: 2048 個の符号語のうち、硬判定と食い違うビットの |LLR| の和が最小のもの）。
/// `llr[i]` は符号語のビット (14−i) の対数尤度比で、正なら 1 らしい。戻り値は (データ, 選んだ符号語と硬判定の違うビット数)。
/// 同じ評価値ではデータの小さい方を採る（決定的にするため）。
pub fn hamming15_decode_soft(llr: &[f32; 15]) -> (u16, u8) {
    let hard = llr.iter().fold(0u16, |a, &v| (a << 1) | u16::from(v > 0.0));
    let mut best = (f32::INFINITY, 0u16);
    for (d, &cw) in HAMMING_CODEWORDS.iter().enumerate() {
        let diff = cw ^ hard;
        if diff == 0 {
            return (d as u16, 0);
        }
        let mut m = 0.0f32;
        for (i, v) in llr.iter().enumerate() {
            if (diff >> (14 - i)) & 1 == 1 {
                m += v.abs();
            }
        }
        if m < best.0 {
            best = (m, d as u16);
        }
    }
    let d = best.1;
    (d, (HAMMING_CODEWORDS[d as usize] ^ hard).count_ones() as u8)
}

fn mask(width: u8) -> u32 {
    (1u32 << width) - 1
}

/// û0..û7 → 変調した符号ベクトル ĉ0..ĉ7（式 81〜94）。各語は幅を超えるビットを捨てる。
pub fn encode(info: [u16; 8]) -> [u32; 8] {
    let u: [u16; 8] = core::array::from_fn(|i| info[i] & mask(U_WIDTHS[i]) as u16);
    let m = modulation_masks(u[0]);
    let mut c = [0u32; 8];
    for i in 0..4 {
        c[i] = golay23_encode(u[i]) ^ m[i];
    }
    for i in 4..7 {
        c[i] = u32::from(hamming15_encode(u[i])) ^ m[i];
    }
    c[7] = u32::from(u[7]);
    c
}

/// û0..û7 → 送る順の 144 ビット（[`encode`] → [`interleave`]）。
pub fn encode_frame(info: [u16; 8]) -> [u8; FRAME_BITS] {
    interleave(&encode(info))
}

/// 受信した c̃0..c̃7（硬判定）を復号する。
pub fn decode(c: [u32; 8]) -> FecResult {
    let mut info = [0u16; 8];
    let mut errors = [0u8; 7];
    let (u0, e0) = golay23_decode(c[0] & mask(23));
    info[0] = u0;
    errors[0] = e0;
    let m = modulation_masks(u0);
    for i in 1..4 {
        let (u, e) = golay23_decode((c[i] ^ m[i]) & mask(23));
        info[i] = u;
        errors[i] = e;
    }
    for i in 4..7 {
        let (u, e) = hamming15_decode(((c[i] ^ m[i]) & mask(15)) as u16);
        info[i] = u;
        errors[i] = e;
    }
    info[7] = (c[7] & mask(7)) as u16;
    FecResult {
        info,
        errors,
        soft: false,
    }
}

/// 送る順の 144 ビット（硬判定）を復号する（[`deinterleave`] → [`decode`]）。
pub fn decode_frame(bits: &[u8; FRAME_BITS]) -> FecResult {
    decode(deinterleave(bits))
}

/// 軟判定の符号ベクトル。各配列の index 0 が語の MSB（ビット N−1）、値は対数尤度比（正なら 1 らしい）。
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SoftVectors {
    pub golay: [[f32; 23]; 4],
    pub hamming: [[f32; 15]; 3],
    pub c7: [f32; 7],
}

/// 送る順の 144 個の LLR → 符号ベクトルごとの LLR（付属書 H の逆）。
pub fn deinterleave_soft(llr: &[f32; FRAME_BITS]) -> SoftVectors {
    let mut s = SoftVectors {
        golay: [[0.0; 23]; 4],
        hamming: [[0.0; 15]; 3],
        c7: [0.0; 7],
    };
    for (t, &v) in llr.iter().enumerate() {
        let (j, n) = channel_bit_position(t);
        let w = C_WIDTHS[j] as usize;
        let i = w - 1 - n;
        match j {
            0..=3 => s.golay[j][i] = v,
            4..=6 => s.hamming[j - 4][i] = v,
            _ => s.c7[i] = v,
        }
    }
    s
}

/// 変調ベクトルのビットが 1 の位置の LLR の符号を反転する（PN を外す）。
fn demodulate_llr<const N: usize>(llr: &[f32; N], m: u32) -> [f32; N] {
    core::array::from_fn(|i| {
        if (m >> (N - 1 - i)) & 1 == 1 {
            -llr[i]
        } else {
            llr[i]
        }
    })
}

/// 軟判定の復号。c0 を軟判定（Chase-II）で直して û0 を得て、m̂1..m̂6 の 1 の位置の LLR の符号を反転してから
/// c1..c3 を Chase-II、c4..c6 を最尤で直す。c7 は硬判定するだけ。ε は選んだ符号語と硬判定の違うビット数。
pub fn decode_soft(s: &SoftVectors) -> FecResult {
    let mut info = [0u16; 8];
    let mut errors = [0u8; 7];
    let (u0, e0) = golay23_decode_soft(&s.golay[0]);
    info[0] = u0;
    errors[0] = e0;
    let m = modulation_masks(u0);
    for i in 1..4 {
        let (u, e) = golay23_decode_soft(&demodulate_llr(&s.golay[i], m[i]));
        info[i] = u;
        errors[i] = e;
    }
    for i in 4..7 {
        let (u, e) = hamming15_decode_soft(&demodulate_llr(&s.hamming[i - 4], m[i]));
        info[i] = u;
        errors[i] = e;
    }
    info[7] =
        s.c7.iter()
            .fold(0u16, |a, &v| (a << 1) | u16::from(v > 0.0));
    FecResult {
        info,
        errors,
        soft: true,
    }
}

/// 送る順の 144 個の LLR を軟判定で復号する（[`deinterleave_soft`] → [`decode_soft`]）。
pub fn decode_frame_soft(llr: &[f32; FRAME_BITS]) -> FecResult {
    decode_soft(&deinterleave_soft(llr))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// 付属書 H は 144 ビットの置換で、同じ符号ベクトルのビットの間隔は最小 3 シンボル（§7.5）。
    #[test]
    fn annex_h_is_a_permutation_with_min_separation_3() {
        let mut seen = [[false; 23]; 8];
        let mut last = [None::<usize>; 8];
        let mut min_sep = [usize::MAX; 8];
        for (s, sym) in ANNEX_H.iter().enumerate() {
            for &(j, n) in sym {
                let (j, n) = (j as usize, n as usize);
                assert!(n < C_WIDTHS[j] as usize);
                assert!(!seen[j][n], "c{j}({n}) が 2 回");
                seen[j][n] = true;
                if let Some(p) = last[j] {
                    min_sep[j] = min_sep[j].min(s - p);
                }
                last[j] = Some(s);
            }
        }
        for j in 0..8 {
            assert!(seen[j][..C_WIDTHS[j] as usize].iter().all(|&x| x));
            assert_eq!(min_sep[j], 3, "c{j}");
        }
    }

    /// Hamming のシンドローム表は 0 以外の 15 個すべてが埋まっている（完全符号）。
    #[test]
    fn hamming_syndrome_table_is_complete() {
        assert_eq!(HAMMING_SYNDROME[0], 0);
        let mut seen = 0u16;
        for &e in &HAMMING_SYNDROME[1..] {
            assert_eq!(e.count_ones(), 1);
            seen |= e;
        }
        assert_eq!(seen, 0x7fff);
    }

    /// 全 1 ビット誤りを直す。
    #[test]
    fn hamming_corrects_every_single_error() {
        for d in [0u16, 1, 0x2aa, 0x555, 0x7ff, 1234] {
            let c = hamming15_encode(d);
            assert_eq!(hamming15_decode(c), (d, 0));
            for k in 0..15 {
                assert_eq!(hamming15_decode(c ^ (1 << k)), (d, 1), "d={d} k={k}");
            }
        }
    }
}
