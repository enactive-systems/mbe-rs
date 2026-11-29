//! 半速度の欄の分解（BABA-1 §5.1 の表 5〜8、§4 の表 4、§7.2 の表 10 と付属書 J）。
//!
//! # 出自
//! - 音声フレームの û0..û3 ⇄ b0..b8: BABA-1 §5.1「Bit Prioritization」（印刷 14〜15 ページ）の
//!   本文と表 5（û0）・表 6（û1）・表 7（û2）・表 8（û3）。`SEGMENTS` はこの 4 表の転記。
//!   û は下位詰め、MSB が最上位ビット（同節の取り決め）。
//! - フレームの種類: §4 の表 4（b0 0–119 音声 / 120–123 消失 / 124–125 無音 / 126–127 トーン）。
//!   無音の送出は b0 = 124（同節）。
//! - トーンフレーム: §7.2 の表 10。û0 の上位 6 ビットが 63、AD(6..1)=û0 の下位 6 ビット、
//!   ID は û1・û2・û3 に 4 回、AD(0)=û3 のビット 4、û3 の下位 4 ビットは 0。
//!   ID の意味（単音の周波数 31.25·ID Hz など）は §7.2 の表 9 と付属書 J。
//!
//! # 種類の判定
//! トーンの判定は §7（PDF 30 ページ）のデコーダの規則に従う: û0 の上位 6 ビット（b0 の上位 4 ビット
//! ＋ b1 の上位 2 ビット）が 63 ならトーン（同節は「b0 が 126〜127 に相当」、§7.2 は「120 ≤ b0 ≤ 127」と書く）。
//! トーンフレームでは b0 の下位 3 ビット（û3 のビット 11..9）が ID の一部になるので、b0 だけでは判定できない。
//! この 6 ビットの規則は表 4 より先に見る（例: b0 = 124 でも b1 ≥ 24 ならトーン）。
//! 外れたときだけ b0 を表 4 に当てる。b0 = 126・127 でも û0 の上位 6 ビットが 63 でなければ
//! トーンではなく消失として扱う（コントローラの裁定。トーンの欄が読めない）。
//!
//! mbelib は b0 だけで分類するので、ARIB STD-T102 の例のトーンの語 [4078, 530, 144, 9248]
//! （b0 として読むと 122）を消失と見る。ここではトーン（ID=33、AD=92）。
//! ⚠この語は ARIB STD-T102 の例で、BABA-1 には独立した期待値（ID・AD）が無い。
//! 「ID=33、AD=92」は本実装による表 10 の読みで、自己整合の確認であって外部の検証ではない
//! （外部の事実は T102 の規格がこの語をトーンフレームと呼ぶことだけ）。

use super::{B_WIDTHS, HalfRateFrame, ToneFields, VoiceFields};

/// 欄 b_i の一部（b の bit `b_hi` から下へ `width` ビット）が û_w の bit `lo` から上へ `width` ビットに入る。
/// 表 5〜8 の転記: (b の番号, b 側の最上位ビット, 幅, û の番号, û 側の最下位ビット)。
const SEGMENTS: [(usize, u8, u8, usize, u8); 18] = [
    // 表 5: û0
    (0, 6, 4, 0, 8),
    (1, 4, 4, 0, 4),
    (2, 4, 4, 0, 0),
    // 表 6: û1
    (3, 8, 8, 1, 4),
    (4, 6, 4, 1, 0),
    // 表 7: û2
    (5, 4, 4, 2, 7),
    (6, 3, 3, 2, 4),
    (7, 3, 3, 2, 1),
    (8, 2, 1, 2, 0),
    // 表 8: û3（上位から）
    (1, 0, 1, 3, 13),
    (2, 0, 1, 3, 12),
    (0, 2, 3, 3, 9),
    (3, 0, 1, 3, 8),
    (4, 2, 3, 3, 5),
    (5, 0, 1, 3, 4),
    (6, 0, 1, 3, 3),
    (7, 0, 1, 3, 2),
    (8, 1, 2, 3, 0),
];

/// û の各語の幅（12, 12, 11, 14）。
const INFO_WIDTHS: [u8; 4] = [12, 12, 11, 14];

fn mask(width: u8) -> u16 {
    (1u16 << width) - 1
}

/// û0..û3 から b0..b8 を取り出す（種類は見ない）。
fn extract_b(info: [u16; 4]) -> [u16; 9] {
    let mut b = [0u16; 9];
    for &(bi, hi, width, w, lo) in &SEGMENTS {
        let v = (info[w] >> lo) & mask(width);
        b[bi] |= v << (hi + 1 - width);
    }
    b
}

/// 表 10 のトーン欄を取り出す。
fn extract_tone(info: [u16; 4]) -> ToneFields {
    let bit = |w: usize, n: u8| ((info[w] >> n) & 1) as u8;
    // ID は 4 回入っている（上から û1[11..4]、û1[3..0]+û2[10..7]、û2[6..0]+û3[13]、û3[12..5]）。
    let c1 = ((info[1] >> 4) & 0xff) as u8;
    let c2 = (((info[1] & 0xf) << 4) | ((info[2] >> 7) & 0xf)) as u8;
    let c3 = ((((info[2] & 0x7f) << 1) as u8) | bit(3, 13)) as u8;
    let c4 = ((info[3] >> 5) & 0xff) as u8;
    // ビットごとの多数決。2 対 2 に割れたら先頭のコピーを採る。
    let mut index = 0u8;
    for n in 0..8 {
        let ones = [c1, c2, c3, c4]
            .iter()
            .filter(|c| (*c >> n) & 1 == 1)
            .count();
        let v = match ones {
            0 | 1 => 0,
            3 | 4 => 1,
            _ => (c1 >> n) & 1,
        };
        index |= v << n;
    }
    let amplitude = ((((info[0] & 0x3f) as u8) << 1) | bit(3, 4)) as u8;
    ToneFields { index, amplitude }
}

/// 各語を幅（12, 12, 11, 14）で切る。
fn masked(info: [u16; 4]) -> [u16; 4] {
    core::array::from_fn(|i| info[i] & mask(INFO_WIDTHS[i]))
}

/// û0..û3 → フレーム（§5.1 表 5〜8 → §4 表 4。トーンは §7.2 表 10）。
pub fn unpack(info: [u16; 4]) -> HalfRateFrame {
    let info = masked(info);
    if info[0] >> 6 == 63 {
        return HalfRateFrame::Tone(extract_tone(info));
    }
    let b = extract_b(info);
    match b[0] {
        0..=119 => HalfRateFrame::Voice(VoiceFields { b }),
        120..=123 => HalfRateFrame::Erasure,
        124..=125 => HalfRateFrame::Silence,
        // û0 の上位 6 ビットが 63 でない b0 = 126・127 はトーンの欄が読めないので消失
        _ => HalfRateFrame::Erasure,
    }
}

/// û0..û3 から欄 b0..b8 を取り出す（種類は見ない。表 5〜8）。
/// 無音フレームの振幅は音声と同じ欄から復号する（§4.1 の末尾: §4.4 の手順）ので、
/// [`HalfRateFrame::Silence`] が持たない欄を復号器（`halfrate::decoder`）がここで読む。
pub fn fields(info: [u16; 4]) -> VoiceFields {
    let info = masked(info);
    VoiceFields { b: extract_b(info) }
}

/// b0..b8 → û0..û3。
fn insert_b(b: [u16; 9]) -> [u16; 4] {
    let mut info = [0u16; 4];
    for &(bi, hi, width, w, lo) in &SEGMENTS {
        let v = (b[bi] >> (hi + 1 - width)) & mask(width);
        info[w] |= v << lo;
    }
    info
}

/// フレーム → û0..û3。消失は b0 = 120、無音は b0 = 124（§4）、ほかの欄は 0。
/// 音声の欄は幅を超えるビットを捨てる。音声の b0 ≤ 119 は呼び出し側の責任（debug では assert、
/// release では種類が変わらないよう 119 に丸める）。
pub fn pack(f: &HalfRateFrame) -> [u16; 4] {
    match f {
        HalfRateFrame::Voice(v) => {
            let mut b = v.b;
            for (x, &w) in b.iter_mut().zip(B_WIDTHS.iter()) {
                *x &= mask(w);
            }
            debug_assert!(b[0] <= 119, "音声の b0 は 0..=119");
            b[0] = b[0].min(119);
            insert_b(b)
        }
        HalfRateFrame::Erasure => insert_b([120, 0, 0, 0, 0, 0, 0, 0, 0]),
        HalfRateFrame::Silence => insert_b([124, 0, 0, 0, 0, 0, 0, 0, 0]),
        HalfRateFrame::Tone(t) => {
            let id = t.index as u16;
            let ad = (t.amplitude & 0x7f) as u16;
            let u0 = (63 << 6) | (ad >> 1);
            let u1 = (id << 4) | (id >> 4);
            let u2 = ((id & 0xf) << 7) | (id >> 1);
            let u3 = ((id & 1) << 13) | (id << 5) | ((ad & 1) << 4);
            [u0, u1, u2, u3]
        }
    }
}
