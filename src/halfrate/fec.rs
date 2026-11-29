//! 半速度のチャネル符号（BABA-1 §5.2・§5.3）。
//!
//! 出自:
//! - 符号ベクトルの作り方は BABA-1 §5.2 式 47〜50: ĉ0 = û0·G24,12、ĉ1 = û1·G23,12 + m̂1、ĉ2 = û2、ĉ3 = û3。
//! - 変調ベクトル m̂1 は §5.3 式 52〜54: pr(0) = 16·û0、pr(n) = 173·pr(n−1) + 13849 − 65536·⌊(173·pr(n−1) + 13849)/65536⌋
//!   （＝ mod 65536）、m̂1 の n 番目（左端 = MSB から数えて n = 1..23）= ⌊pr(n)/32768⌋。
//! - 復号は §5.3 末尾の記述どおり: c̃0 を拡張 Golay で直して û0 を得て、そこから m̂1 を作り直して c̃1 から外し、
//!   Golay(23,12) で直す。c̃2・c̃3 は誤り訂正しない。
//! - ε0・ε1（[`FecResult::errors`]）は各符号語で訂正・検出したビット数（§5.5。パリティ部も数える）。
//! - §5.4 のビットインタリーブ（付属書 H の 72 ビットの並び）はこの段階の範囲外。空中の並びは呼び出し側
//!   （例: t102 の `code_vectors`）が受け持ち、ここは符号ベクトル c0..c3 から先だけを扱う。
//!
//! ε と訂正不能の定義（硬判定・軟判定で共通）:
//! - ε = 誤り訂正が受信した硬判定から変えたビット数。軟判定では、選んだ符号語と硬判定（LLR の符号）の
//!   ハミング距離。c0 の訂正不能（[`FecResult::c0_uncorrectable`]）は c0 の ε が 4 以上のとき。
//! - 軟判定（Chase）は硬判定の訂正能力 3 を超えて直すので ε0 が 4〜9 になることがあり、§5.6 のフレーム繰り返しの規則
//!   （ε0 ≥ 4、または ε0 ≥ 2 かつ εT ≥ 6）をそのまま掛けると、正しく直した語の多くを捨てる（Eb/N0 3dB の BPSK で正しい語の約 18%）。
//!   そのため結果に [`FecResult::soft`] を立て、復号器は既定で閾値を上げた `decoder::RepeatRule::SOFT` を掛ける
//!   （規格からの逸脱。測定と理由は `decoder` の doc と PROVENANCE）。[`FecResult::c0_uncorrectable`] は硬判定と同じ
//!   「ε0 ≥ 4」の意味のまま残す（blip25 との比べ合わせ用。軟判定の結果では復号器はこれを使わない）。
//!
//! 実データ（T102 の実録音の軟値、t102 が blip25 に渡した量子化 i8。録音はこのリポジトリに入れていない）では、[`decode_soft`] の info は
//! blip25 の軟判定と 320/320 一致（硬判定の [`decode`] は 317/320）。
//!
//! 向き: 各語は u32/u16 の下位に右詰めし、MSB が §5.2 の「左端」のビット。

use super::FecResult;
use crate::fec::golay::{
    golay23_decode, golay23_decode_soft, golay23_encode, golay24_decode, golay24_decode_soft,
    golay24_encode,
};

/// û0 から作る変調ベクトル（§5.3 式 52〜54）。添字は符号ベクトルの番号で、c1 の 23 ビットだけが非零。
pub fn modulation_masks(u0: u16) -> [u32; 4] {
    let mut pr = 16 * u32::from(u0 & 0xfff);
    let mut m1 = 0u32;
    for _ in 1..=23 {
        pr = (173 * pr + 13849) % 65536;
        m1 = (m1 << 1) | (pr / 32768);
    }
    [0, m1, 0, 0]
}

/// û0..û3 → ĉ0..ĉ3（白色化込み）。
pub fn encode(info: [u16; 4]) -> [u32; 4] {
    let m = modulation_masks(info[0]);
    [
        golay24_encode(info[0]),
        golay23_encode(info[1]) ^ m[1],
        u32::from(info[2] & 0x7ff),
        u32::from(info[3] & 0x3fff),
    ]
}

/// 受信した c̃0..c̃3（硬判定）を復号する。
pub fn decode(c: [u32; 4]) -> FecResult {
    let (u0, e0, bad) = golay24_decode(c[0]);
    let m = modulation_masks(u0);
    let (u1, e1) = golay23_decode(c[1] ^ m[1]);
    FecResult {
        info: [u0, u1, (c[2] & 0x7ff) as u16, (c[3] & 0x3fff) as u16],
        errors: [e0, e1],
        c0_uncorrectable: bad,
        soft: false,
        hard_errors: [e0, e1],
    }
}

/// 軟判定の符号ベクトル。各配列の index 0 が語の MSB、値は対数尤度比（正なら 1 らしい）。
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SoftVectors {
    pub c0: [f32; 24],
    pub c1: [f32; 23],
    pub c2: [f32; 11],
    pub c3: [f32; 14],
}

/// LLR の配列の硬判定（index 0 が MSB）。
fn hard<const N: usize>(llr: &[f32; N]) -> u16 {
    llr.iter().fold(0u16, |a, &v| (a << 1) | u16::from(v > 0.0))
}

/// 24 ビットまでの LLR の配列の硬判定（index 0 が MSB）。
fn hard_word(llr: &[f32]) -> u32 {
    llr.iter().fold(0u32, |a, &v| (a << 1) | u32::from(v > 0.0))
}

/// 軟判定の復号。c0 を軟判定で直して û0 を得て、m̂1 のビットが 1 の位置の c1 の LLR の符号を反転してから
/// c1 を軟判定で直す。c2・c3 は硬判定するだけ。訂正数は選んだ符号語と硬判定の違うビット数。
pub fn decode_soft(s: &SoftVectors) -> FecResult {
    let (u0, e0, bad) = golay24_decode_soft(&s.c0);
    let m1 = modulation_masks(u0)[1];
    let c1: [f32; 23] = core::array::from_fn(|i| {
        if (m1 >> (22 - i)) & 1 == 1 {
            -s.c1[i]
        } else {
            s.c1[i]
        }
    });
    let (u1, e1) = golay23_decode_soft(&c1);
    // 同じ受信の硬判定の ε（ε_R の更新元を選べるように持つ。LLR 0 は硬判定 0 = `hard` と同じ）
    let hard_errors = decode([hard_word(&s.c0), hard_word(&s.c1), 0, 0]).errors;
    FecResult {
        info: [u0, u1, hard(&s.c2), hard(&s.c3)],
        errors: [e0, e1],
        c0_uncorrectable: bad,
        soft: true,
        hard_errors,
    }
}
