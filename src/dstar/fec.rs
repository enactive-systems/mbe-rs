//! D-STAR の 72 ビットの音声フレーム（AMBE 3600x2400）の誤り訂正: インタリーブ・白色化・拡張 Golay(24,12) × 2。
//!
//! # 構造
//! 72 チャネルビット = 3 つの 24 ビットの語:
//! - ĉ0 = 拡張 Golay(24,12)(û0)。û0 = 音声ビット s0..s11（MSB が s0）。
//! - ĉ1 = 拡張 Golay(24,12)(û1) ⊕ m̂1。û1 = s12..s23。m̂1 は û0 から作る 24 ビットの PN（[`pn_mask`]）。
//! - ĉ2 = s24..s47（保護なし、MSB が s24）。
//!
//! 語の中のビットの番号は 23（MSB）..0。拡張 Golay は `fec::golay::golay24_encode` と同じ形（上位 12 ビットがデータ、
//! 次の 11 ビットが Golay(23,12) のパリティ、ビット 0 が全体の偶パリティ）。
//!
//! # 出自（PROVENANCE 第 2 期 課題 D）
//! JARL の D-STAR 規格は音声フレームの中身を定めていない。mbelib（ISC）の `ambe3600x2400.c` から読んだ事実は
//! 「c0 は Golay(24,12)（mbelib は先頭 23 ビットだけを Golay(23,12) で直す）、c1 は Golay(23,12) で、
//! c0 のデータから pr(0) = 16·û0、pr(n) = (173·pr(n−1) + 13849) mod 65536 の上位ビットを掛ける、c2 11 ビット・c3 14 ビットは保護なし、
//! 49 ビットのうち c2 の MSB は使わない」まで（空中の 72 ビットの並びは mbelib に無い）。
//! 並びとそれ以外は、**実チップが符号化したフレーム**（greyfoxsolid/vocoder の参照データ: DVSI のエンコーダの出力 6955 枚。
//! データだけを使い、コードは読んでいない）から次の手順で導いた（スクリプトは scratchpad、結果は下の表）:
//! 1. 72 ビットの列の GF(2) の線形関係（定数項つき）を全フレームで求めると、ちょうど 12 本・どれも重さ 8 の関係が出る
//!    （= 拡張 Golay の双対の octad）⟹ ĉ0 の 24 位置。
//! 2. ピッチの番号 b0 だけを 0..119 と振った 120 種のフレーム（チップで高調波の本数を測ったプローブ）で、b0 の 7 ビットの位置を読む。
//! 3. 同じプローブで、残る位置の列を上の PN の列と照合する: û0 の残り 6 ビット（定数）の 64 通りのうち 1 つだけで
//!    23 位置すべてが PN の n 番目の列と一致する ⟹ ĉ1 の位置と並び、PN の式そのものの確認。
//! 4. ĉ0 の位置を Golay(24,12) の標準形へ写す並びを、b0 の 6 ビットを固定して探すと 3 通り残る。うち 1 つ（下の規則的な並び）だけで
//!    6955/6955 枚の ĉ1 が PN を外したあと符号語になる（他の 2 通りは 6637・6589 枚が符号語でない）。
//! 5. mbelib が使わないビット（c2 の MSB）は空中の 66 番で、「PN を外した ĉ1 の 23 ビットの偶パリティ ⊕ pr(24)」と 6955/6955 一致する
//!    ⟹ ĉ1 も拡張 Golay(24,12) で、PN は 24 ビットすべてに掛かる（mbelib は 4 誤りの検出を使っていない）。
//! 6. 保護なしの 24 位置は、ĉ0・ĉ1 と同じ「3 バイトごとの繰り返し・隣り合う 2 ビットが番号 r と r+12」の形を仮定すると
//!    残る並べ替えは 6 通り。プローブ（全有声 = b1 が 15）で b1 の 4 位置が 1 であることから 2 通りに絞り、
//!    （a）有声の旗のビットが 1 になる割合が低い帯ほど低い（0.43・0.29・0.18・0.12）こと、（b）b2・b3・b4 の下位ビットの候補が
//!    位置の分かっている上位ビットと相互情報量を持つこと（0.27・0.26 / 0.15・0.13 / 0.15・0.12 bit、乱数の位置は 0.01〜0.04）、
//!    （c）HOC の欄の 4 ビットの全相関が全 715 通りの 4 位置の組の上位（b6 は 3 位、b7 は 7 位。外した方の並べ替えは乱数並み）で決めた。
//! 7. 公開の D-STAR の無音フレーム（9E 8D 32 88 26 1A 3F 61 E8）はこの並びで ĉ0・ĉ1 とも誤り 0、b0 = 124（背景雑音）になる。
//!
//! # 空中のビットの順序
//! 9 バイトのフレーム（ircDDBGateway の `.ambe` やチップの出力のバイト列）のビット k は `frame[k / 8] >> (k % 8) & 1`
//! （バイトの LSB が先。D-STAR の空中の順序）。

use crate::fec::golay::{golay24_chase, golay24_decode, golay24_encode};

/// チャネルビットの数（20ms あたり）。
pub const CHANNEL_BITS: usize = 72;
/// チャネルのバイト数。
pub const CHANNEL_BYTES: usize = 9;
/// 音声ビットの数（2400 bps × 20ms）。
pub const SPEECH_BITS: usize = 48;

/// 24 ビットごとの繰り返しの中の偶数の位置 → (語, 番号の下位)。語 0 = ĉ0、1 = ĉ1、2 = ĉ2（保護なし）。
/// 位置 o（偶数）の番号は 4·(2 − 繰り返しの番号) + 下位、o + 1 はその + 12。
const EVEN_SLOT: [(u8, u8); 12] = [
    (0, 2), // 0
    (2, 3), // 2
    (1, 3), // 4
    (0, 3), // 6
    (1, 1), // 8
    (0, 1), // 10
    (2, 2), // 12
    (1, 2), // 14
    (2, 0), // 16
    (1, 0), // 18
    (0, 0), // 20
    (2, 1), // 22
];

const fn build_interleave() -> [(u8, u8); CHANNEL_BITS] {
    let mut t = [(0u8, 0u8); CHANNEL_BITS];
    let mut k = 0;
    while k < CHANNEL_BITS {
        let block = k / 24;
        let o = k % 24;
        let (v, low) = EVEN_SLOT[o / 2];
        let r = 4 * (2 - block as u8) + low + if o % 2 == 1 { 12 } else { 0 };
        t[k] = (v, r);
        k += 1;
    }
    t
}

/// 空中のビット k → (語 0..=2, 語の中の番号 23..=0)。
pub const INTERLEAVE: [(u8, u8); CHANNEL_BITS] = build_interleave();

/// 誤り訂正の結果。
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct FecResult {
    /// 音声ビット s0..s47（0/1、直列 = 優先度の順）
    pub speech: [u8; SPEECH_BITS],
    /// ĉ0・ĉ1 の訂正数 ε0・ε1（パリティ部も数える。軟判定では選んだ符号語と硬判定のハミング距離）
    pub errors: [u8; 2],
    /// ĉ0・ĉ1 の訂正不能（硬判定は 4 誤りの検出、軟判定は距離 4 以上）
    pub uncorrectable: [bool; 2],
    /// 軟判定の結果か
    pub soft: bool,
}

impl FecResult {
    /// ε0 + ε1
    pub fn error_total(&self) -> u32 {
        self.errors[0] as u32 + self.errors[1] as u32
    }
}

/// û0 から作る ĉ1 の白色化の 24 ビット（MSB が語の番号 23）。pr(0) = 16·û0、pr(n) = (173·pr(n−1) + 13849) mod 65536、
/// n 番目（n = 1..24）のビット = ⌊pr(n)/32768⌋（mbelib の式。n = 24 はデータから確かめた。モジュールの doc）。
pub fn pn_mask(u0: u16) -> u32 {
    let mut pr = 16 * u32::from(u0 & 0xfff);
    let mut m = 0u32;
    for _ in 0..24 {
        pr = (173 * pr + 13849) % 65536;
        m = (m << 1) | (pr >> 15);
    }
    m
}

/// 9 バイト → 72 ビット（バイトの LSB が先）。
pub fn bits_from_bytes(frame: &[u8; CHANNEL_BYTES]) -> [u8; CHANNEL_BITS] {
    core::array::from_fn(|k| (frame[k / 8] >> (k % 8)) & 1)
}

/// 72 ビット → 9 バイト。
pub fn bytes_from_bits(bits: &[u8; CHANNEL_BITS]) -> [u8; CHANNEL_BYTES] {
    let mut out = [0u8; CHANNEL_BYTES];
    for (k, &b) in bits.iter().enumerate() {
        out[k / 8] |= (b & 1) << (k % 8);
    }
    out
}

/// 72 ビット → 3 つの 24 ビットの語（ĉ1 は白色化されたまま）。
pub fn deinterleave(ch: &[u8; CHANNEL_BITS]) -> [u32; 3] {
    let mut w = [0u32; 3];
    for (k, &(v, r)) in INTERLEAVE.iter().enumerate() {
        w[v as usize] |= u32::from(ch[k] & 1) << r;
    }
    w
}

/// 3 つの 24 ビットの語 → 72 ビット。
pub fn interleave(w: &[u32; 3]) -> [u8; CHANNEL_BITS] {
    core::array::from_fn(|k| {
        let (v, r) = INTERLEAVE[k];
        ((w[v as usize] >> r) & 1) as u8
    })
}

fn word(s: &[u8], from: usize, n: usize) -> u32 {
    s[from..from + n]
        .iter()
        .fold(0u32, |a, &b| (a << 1) | u32::from(b & 1))
}

fn put(s: &mut [u8], from: usize, n: usize, v: u32) {
    for i in 0..n {
        s[from + i] = ((v >> (n - 1 - i)) & 1) as u8;
    }
}

/// 音声ビット 48 → 72 チャネルビット。
pub fn encode(speech: &[u8; SPEECH_BITS]) -> [u8; CHANNEL_BITS] {
    let u0 = word(speech, 0, 12) as u16;
    let u1 = word(speech, 12, 12) as u16;
    interleave(&[
        golay24_encode(u0),
        golay24_encode(u1) ^ pn_mask(u0),
        word(speech, 24, 24),
    ])
}

/// 音声ビット 48 → 9 バイト。
pub fn encode_bytes(speech: &[u8; SPEECH_BITS]) -> [u8; CHANNEL_BYTES] {
    bytes_from_bits(&encode(speech))
}

fn assemble(u0: u16, u1: u16, w2: u32) -> [u8; SPEECH_BITS] {
    let mut s = [0u8; SPEECH_BITS];
    put(&mut s, 0, 12, u32::from(u0));
    put(&mut s, 12, 12, u32::from(u1));
    put(&mut s, 24, 24, w2);
    s
}

/// 72 チャネルビット（硬判定）の復号。ĉ0 を直して û0 を得て、PN を外した ĉ1 を直す。
pub fn decode(ch: &[u8; CHANNEL_BITS]) -> FecResult {
    let w = deinterleave(ch);
    let (u0, e0, bad0) = golay24_decode(w[0]);
    let (u1, e1, bad1) = golay24_decode(w[1] ^ pn_mask(u0));
    FecResult {
        speech: assemble(u0, u1, w[2]),
        errors: [e0, e1],
        uncorrectable: [bad0, bad1],
        soft: false,
    }
}

/// 9 バイトの復号（硬判定）。
pub fn decode_bytes(frame: &[u8; CHANNEL_BYTES]) -> FecResult {
    decode(&bits_from_bytes(frame))
}

/// 72 個の LLR（空中のビットの順、正 = 1）の軟判定の復号。ĉ0・ĉ1 は Chase-II（`fec::golay::golay24_chase`）、
/// ĉ1 は û0 から作った PN のビットが 1 の位置の LLR の符号を反転してから直す。ĉ2 は硬判定。
pub fn decode_soft(llr: &[f32; CHANNEL_BITS]) -> FecResult {
    // 語ごとの LLR（添字 i が語のビット 23 − i）
    let mut l = [[0.0f32; 24]; 3];
    for (k, &(v, r)) in INTERLEAVE.iter().enumerate() {
        l[v as usize][23 - r as usize] = llr[k];
    }
    let d0 = golay24_chase(&l[0]);
    let u0 = (d0.codeword >> 12) as u16;
    let m = pn_mask(u0);
    let c1: [f32; 24] = core::array::from_fn(|i| {
        if (m >> (23 - i)) & 1 == 1 {
            -l[1][i]
        } else {
            l[1][i]
        }
    });
    let d1 = golay24_chase(&c1);
    let w2 = l[2]
        .iter()
        .fold(0u32, |a, &v| (a << 1) | u32::from(v > 0.0));
    FecResult {
        speech: assemble(u0, (d1.codeword >> 12) as u16, w2),
        errors: [d0.distance, d1.distance],
        uncorrectable: [d0.distance >= 4, d1.distance >= 4],
        soft: true,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn interleave_is_a_permutation() {
        let mut seen = [[false; 24]; 3];
        for &(v, r) in INTERLEAVE.iter() {
            assert!(!seen[v as usize][r as usize]);
            seen[v as usize][r as usize] = true;
        }
    }

    /// 導いた並び（モジュールの doc の手順 1〜5 の結果）の一部を直に固定する（規則の書き換えの誤りの検出）。
    #[test]
    fn interleave_matches_the_derived_positions() {
        // ĉ0（手順 1・4）
        for (k, r) in [
            (0, 10),
            (1, 22),
            (7, 23),
            (31, 19),
            (34, 5),
            (68, 0),
            (69, 12),
        ] {
            assert_eq!(INTERLEAVE[k], (0, r), "空中の {k}");
        }
        // ĉ1（手順 3・5）: 66 は拡張パリティ（番号 0）
        for (k, r) in [(4, 11), (5, 23), (56, 1), (66, 0), (67, 12)] {
            assert_eq!(INTERLEAVE[k], (1, r), "空中の {k}");
        }
        // 保護なし（手順 6）: 64 = s47（b0 の LSB）、12 = s37（b1 の MSB）
        assert_eq!(INTERLEAVE[64], (2, 0));
        assert_eq!(INTERLEAVE[12], (2, 10));
    }
}
