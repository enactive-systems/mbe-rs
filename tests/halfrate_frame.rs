//! 半速度のビットの並びとフレームの種類（BABA-1 §5.1 表 5〜8、表 4、§7.2 表 10・付属書 J）。

use mbe::halfrate::frame::{pack, unpack};
use mbe::halfrate::{B_WIDTHS, HalfRateFrame, ToneFields, VoiceFields};

/// 固定 seed の xorshift。
struct Rng(u64);
impl Rng {
    fn next(&mut self) -> u64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        self.0
    }
}

#[test]
fn voice_fields_roundtrip() {
    let mut r = Rng(0x1234_5678_9abc_def1);
    for _ in 0..10_000 {
        let mut b = [0u16; 9];
        for (i, &w) in B_WIDTHS.iter().enumerate() {
            b[i] = (r.next() % (1u64 << w)) as u16;
        }
        b[0] = (r.next() % 120) as u16;
        let f = HalfRateFrame::Voice(VoiceFields { b });
        let info = pack(&f);
        assert!(info[0] < 1 << 12 && info[1] < 1 << 12 && info[2] < 1 << 11 && info[3] < 1 << 14);
        // b0 ≤ 119 なら b0 の上位 4 ビットは 1111 にならない（最大 1110）ので、û0 の上位 6 ビットは 63 にならずトーンと誤らない
        assert_eq!(unpack(info), f);
    }
}

/// b0 だけを表 5・表 8 の位置に置いた û（ほかの欄は 0）。
fn info_with_b0(b0: u16) -> [u16; 4] {
    [(b0 >> 3) << 8, 0, 0, (b0 & 7) << 9]
}

#[test]
fn frame_type_follows_table4() {
    for b0 in [0u16, 119] {
        assert!(
            matches!(unpack(info_with_b0(b0)), HalfRateFrame::Voice(_)),
            "{b0}"
        );
    }
    for b0 in [120u16, 123] {
        assert_eq!(unpack(info_with_b0(b0)), HalfRateFrame::Erasure, "{b0}");
    }
    for b0 in [124u16, 125] {
        assert_eq!(unpack(info_with_b0(b0)), HalfRateFrame::Silence, "{b0}");
    }
    // û0 の上位 6 ビットが 63 でない b0 = 126・127 はトーンではなく消失（裁定。トーンは 6 ビットの規則だけで決める）
    for b0 in [126u16, 127] {
        assert_eq!(unpack(info_with_b0(b0)), HalfRateFrame::Erasure, "{b0}");
    }
}

/// 6 ビットの規則（û0 の上位 6 ビット = 63）は表 4 より先に効く。
#[test]
fn six_bit_tone_rule_wins_over_table4() {
    // b0 = 124（表 4 では無音）でも b1 の上位 2 ビットが 1（b1 = 24 以上）ならトーン
    for b1 in [24u16, 31] {
        let mut info = info_with_b0(124);
        info[0] |= (b1 >> 1) << 4; // b1(4..1) → û0 の bit 7..4
        info[3] |= (b1 & 1) << 13; // b1(0) → û3 の bit 13
        assert!(matches!(unpack(info), HalfRateFrame::Tone(_)), "{b1}");
    }
}

/// ID のコピーが 2 対 2 に割れたら先頭のコピー（û1 の上位 8 ビット）に従う。
#[test]
fn tone_id_tie_follows_first_copy() {
    let base = pack(&HalfRateFrame::Tone(ToneFields {
        index: 33,
        amplitude: 92,
    }));
    // ID の bit0 は全コピーで 1。コピー 1（û1 bit4）とコピー 2（û2 bit7）を倒すと 2 対 2 で先頭が 0 → 32
    let mut w = base;
    w[1] ^= 1 << 4;
    w[2] ^= 1 << 7;
    assert!(matches!(
        unpack(w),
        HalfRateFrame::Tone(ToneFields { index: 32, .. })
    ));
    // コピー 3（û3 bit13）とコピー 4（û3 bit5）を倒すと 2 対 2 で先頭が 1 → 33
    let mut w = base;
    w[3] ^= (1 << 13) | (1 << 5);
    assert!(matches!(
        unpack(w),
        HalfRateFrame::Tone(ToneFields { index: 33, .. })
    ));
}

#[test]
fn erasure_and_silence_pack_with_spec_b0() {
    let e = pack(&HalfRateFrame::Erasure);
    assert_eq!(e, info_with_b0(120));
    let s = pack(&HalfRateFrame::Silence);
    assert_eq!(s, info_with_b0(124));
    assert_eq!(unpack(e), HalfRateFrame::Erasure);
    assert_eq!(unpack(s), HalfRateFrame::Silence);
}

#[test]
fn bit_positions_follow_tables_5_to_8() {
    // 各 b の最上位ビットだけ立てた音声フレームで、表の位置に出ることを確かめる
    let mut b = [0u16; 9];
    b[3] = 0x100; // b3(8) → û1 の bit 11
    let u = pack(&HalfRateFrame::Voice(VoiceFields { b }));
    assert_eq!(u, [0, 1 << 11, 0, 0]);
    let mut b = [0u16; 9];
    b[8] = 1; // b8(0) → û3 の bit 0
    assert_eq!(pack(&HalfRateFrame::Voice(VoiceFields { b })), [0, 0, 0, 1]);
    let mut b = [0u16; 9];
    b[8] = 4; // b8(2) → û2 の bit 0
    assert_eq!(pack(&HalfRateFrame::Voice(VoiceFields { b })), [0, 0, 1, 0]);
    let mut b = [0u16; 9];
    b[1] = 1; // b1(0) → û3 の bit 13
    assert_eq!(
        pack(&HalfRateFrame::Voice(VoiceFields { b })),
        [0, 0, 0, 1 << 13]
    );
}

#[test]
fn tone_roundtrip_all_ids_and_amplitudes() {
    for index in 0..=255u8 {
        for amplitude in [0u8, 1, 92, 126, 127] {
            let f = HalfRateFrame::Tone(ToneFields { index, amplitude });
            assert_eq!(unpack(pack(&f)), f);
        }
    }
}

#[test]
fn spec_tone_word_is_a_tone_frame() {
    // 表 10 の読み: û0 上位 6 ビット = 63、AD(6..1) = 101110 = 46、AD(0) = û3 の bit 4 = 0 → AD = 92、
    // ID = û1(11..4) = 00100001 = 33（û1・û2・û3 の 4 つのコピーが一致する）。
    // この語は ARIB STD-T102 の例のトーン語で、BABA-1 に独立した期待値は無い。
    // 以下の ID=33・AD=92 は表 10 の本実装での読みの自己整合（外部検証ではない）。
    // 表 9 では単音 31.25·ID Hz = 1031.25 Hz。付属書 J では 26–38 の行（f0 = 10.417·ID は MBE の基本周波数で、
    // 表 9 の単音の周波数とは別の量）。
    let f = unpack([4078, 530, 144, 9248]);
    assert!(matches!(f, HalfRateFrame::Tone(_)));
    assert_eq!(
        f,
        HalfRateFrame::Tone(ToneFields {
            index: 33,
            amplitude: 92
        })
    );
    assert_eq!(pack(&f), [4078, 530, 144, 9248]);
}

#[test]
fn tone_id_uses_majority_of_four_copies() {
    let mut w = pack(&HalfRateFrame::Tone(ToneFields {
        index: 33,
        amplitude: 92,
    }));
    w[1] ^= 0x10; // コピー 1 の ID の 1 ビットを壊す（残り 3 つが多数）
    assert!(matches!(
        unpack(w),
        HalfRateFrame::Tone(ToneFields { index: 33, .. })
    ));
}
