//! D-STAR の欄・フレームの種類（`dstar::frame`）とパラメータ（`dstar::params`）。

use mbe::dstar::fec::SPEECH_BITS;
use mbe::dstar::frame::{
    DROPPED_2000, Fields, Frame, Rate, ToneFields, ToneFormat, pack, tone_ambe2000, unpack,
};
use mbe::dstar::params::{
    GainMode, LRule, ParamConfig, ParamDecoder, PitchLaw, chip_l, f0_of, pitch, voicing,
};
use mbe::tables::dstar::L_TABLE_MBELIB;

/// 欄は 48 ビットをちょうど 1 回ずつ使う（各ビットを 1 つだけ立てて欄に切ると、どれか 1 つの欄の 1 ビットになる）。
#[test]
fn fields_cover_every_bit_once() {
    let widths = [7u32, 4, 6, 9, 7, 4, 4, 4, 3];
    assert_eq!(widths.iter().sum::<u32>(), SPEECH_BITS as u32);
    for i in 0..SPEECH_BITS {
        let mut s = [0u8; SPEECH_BITS];
        s[i] = 1;
        let f = Fields::from_bits(&s);
        let v = [
            f.b0 as u32,
            f.b1 as u32,
            f.b2 as u32,
            f.b3 as u32,
            f.b4 as u32,
            f.b5 as u32,
            f.b6 as u32,
            f.b7 as u32,
            f.b8 as u32,
        ];
        let ones: u32 = v.iter().map(|x| x.count_ones()).sum();
        assert_eq!(ones, 1, "ビット {i}");
        assert_eq!(f.to_bits(), s);
    }
}

/// mbelib の `ambe_d` の位置（49 ビット、24 番は使わない）と同じ欄: b0 = d0..5,48、b1 = d38..41、b8 = d35..37。
#[test]
fn fields_agree_with_mbelib_ambe_d_positions() {
    // 直列の番号 i は ambe_d の i（i < 24）と i + 1（i ≥ 24）
    let s_of = |d: usize| if d < 24 { d } else { d - 1 };
    let check = |d: &[usize], get: fn(&Fields) -> u32| {
        for (k, &di) in d.iter().enumerate() {
            let mut s = [0u8; SPEECH_BITS];
            s[s_of(di)] = 1;
            assert_eq!(
                get(&Fields::from_bits(&s)),
                1 << (d.len() - 1 - k),
                "ambe_d {di}"
            );
        }
    };
    check(&[0, 1, 2, 3, 4, 5, 48], |f| f.b0 as u32);
    check(&[38, 39, 40, 41], |f| f.b1 as u32);
    check(&[6, 7, 8, 9, 42, 43], |f| f.b2 as u32);
    check(&[10, 11, 12, 13, 14, 15, 16, 44, 45], |f| f.b3 as u32);
    check(&[17, 18, 19, 20, 21, 46, 47], |f| f.b4 as u32);
    check(&[22, 23, 25, 26], |f| f.b5 as u32);
    check(&[27, 28, 29, 30], |f| f.b6 as u32);
    check(&[31, 32, 33, 34], |f| f.b7 as u32);
    check(&[35, 36, 37], |f| f.b8 as u32);
}

#[test]
fn frame_kinds_follow_b0() {
    let mk = |b0| {
        Fields {
            b0,
            ..Fields::default()
        }
        .to_bits()
    };
    for b0 in 0..=123 {
        assert!(matches!(
            unpack(&mk(b0), Rate::R2400, ToneFormat::Ambe2000),
            Frame::Voice(_)
        ));
    }
    assert!(matches!(
        unpack(&mk(124), Rate::R2400, ToneFormat::Ambe2000),
        Frame::Noise(_)
    ));
    assert_eq!(
        unpack(&mk(125), Rate::R2400, ToneFormat::Ambe2000),
        Frame::Erasure
    );
    assert_eq!(
        unpack(&mk(127), Rate::R2400, ToneFormat::Ambe2000),
        Frame::Erasure
    );
}

#[test]
fn tone_frames_round_trip() {
    for index in (5..=122).chain(128..=147) {
        let t = ToneFields::Ambe2000 {
            index,
            amplitude: index.wrapping_mul(37),
        };
        assert_eq!(
            unpack(&pack(&Frame::Tone(t)), Rate::R2400, ToneFormat::Ambe2000),
            Frame::Tone(t)
        );
    }
    // 規格外の番号は消失
    for index in [0u8, 4, 123, 127, 148, 200, 255] {
        let s = pack(&Frame::Tone(ToneFields::Ambe2000 {
            index,
            amplitude: 0,
        }));
        assert_eq!(
            unpack(&s, Rate::R2400, ToneFormat::Ambe2000),
            Frame::Erasure,
            "番号 {index}"
        );
    }
    // AMBE-1000 の DTMF は必ず有効
    for column in 0..4 {
        for row in 0..4 {
            let t = ToneFields::Dtmf {
                column,
                row,
                amplitude: 17 * column + row,
            };
            assert_eq!(
                unpack(
                    &pack(&Frame::Tone(t)),
                    Rate::R2400,
                    ToneFormat::Ambe1000Dtmf
                ),
                Frame::Tone(t)
            );
        }
    }
}

/// 2000 bps のトーンの番号・振幅は広げた並びの別の位置（`ambeplus.c` の `L2000`）で、落とした LSB の位置を使わない。
#[test]
fn rate_2000_tone_fields_avoid_dropped_bits() {
    let mut s = [0u8; SPEECH_BITS];
    for &p in &DROPPED_2000 {
        s[p as usize] = 1;
    }
    assert_eq!(tone_ambe2000(&s, Rate::R2000).0 & 0x1f, 0);
    assert_eq!(tone_ambe2000(&s, Rate::R2000).1, 0);
}

/// チップの則 L = max(9, ⌊0.46288/f0⌋) は b0 = 0 で 9、b0 = 123 で 56 に飽和する。mbelib の表とは多くの b0 で違う。
#[test]
fn chip_l_rule_range_and_difference_from_mbelib() {
    let cfg = ParamConfig::default();
    assert_eq!(pitch(0, &cfg).2, 9);
    assert_eq!(pitch(123, &cfg).2, 56);
    let mut prev = 0;
    let mut differ = 0;
    for b0 in 0..120u8 {
        let l = chip_l(f0_of(b0, PitchLaw::Chip, Rate::R2400));
        assert!(l >= prev, "L は b0 とともに増える");
        prev = l;
        differ += usize::from(l != L_TABLE_MBELIB[b0 as usize] as usize);
    }
    // greyfox の測定: mbelib の表は 120 コード中 102 で違う
    assert_eq!(differ, 102);
    let ml = ParamConfig {
        l_rule: LRule::Mbelib,
        ..cfg
    };
    assert_eq!(pitch(50, &ml).2, L_TABLE_MBELIB[50] as usize);
}

/// ピッチの則の 2 つの測定（チップ・ambe2-c）の差は b0 = 0..119 で 1.3 セント未満。2000 bps は半段ずれる。
#[test]
fn pitch_laws_agree_within_cents() {
    let mut worst = 0.0f64;
    for b0 in 0..120u8 {
        let a = f0_of(b0, PitchLaw::Chip, Rate::R2400);
        let b = f0_of(b0, PitchLaw::AmbePlus, Rate::R2400);
        worst = worst.max((1200.0 * (a / b).log2()).abs());
    }
    assert!(worst < 1.3, "最大 {worst} セント");
    let h = f0_of(40, PitchLaw::Chip, Rate::R2000);
    let a = f0_of(40, PitchLaw::Chip, Rate::R2400);
    let b = f0_of(41, PitchLaw::Chip, Rate::R2400);
    assert!((h - (a * b).sqrt()).abs() < 1e-12);
}

/// 有声/無声の番号 15 は全有声、0 は全無声、8 は 0〜1000Hz だけ有声。
#[test]
fn voicing_table() {
    let (f0, _, l) = pitch(60, &ParamConfig::default());
    let all = voicing(15, f0, l);
    let none = voicing(0, f0, l);
    let low = voicing(8, f0, l);
    for k in 1..=l {
        assert!(all[k] && !none[k]);
        let hz = k as f32 * f0 * 8000.0;
        assert_eq!(low[k], hz < 1000.0, "高調波 {k}（{hz} Hz）");
    }
}

/// 利得: 絶対値は前のフレームに依らず、差分は γ(−1) の半分を足す。2000 bps は表の隣り合う 2 つの値の平均。
#[test]
fn gain_modes() {
    let f = Fields {
        b0: 50,
        b1: 15,
        b2: 30,
        ..Fields::default()
    };
    let g = |mode, rate| {
        let mut d = ParamDecoder::new(ParamConfig {
            gain: mode,
            rate,
            ..ParamConfig::default()
        });
        let a = d.decode(&f, false).gamma;
        let b = d.decode(&f, false).gamma;
        (a, b)
    };
    let ap = mbe::tables::ambeplus::AP_GAIN64;
    let (a, b) = g(GainMode::Absolute, Rate::R2400);
    assert_eq!(a, ap[30] as f32 / 2048.0);
    assert_eq!(a, b);
    let (a, b) = g(GainMode::Differential, Rate::R2400);
    assert_eq!(a, mbe::tables::dstar::DG[30]);
    assert!((b - (mbe::tables::dstar::DG[30] + 0.5 * a)).abs() < 1e-6);
    let (a, _) = g(GainMode::Absolute, Rate::R2000);
    assert_eq!(a, 0.5 * (ap[30] as f32 + ap[31] as f32) / 2048.0);
}

/// 背景雑音のフレームは全高調波が無声。
#[test]
fn noise_frame_is_all_unvoiced() {
    let mut d = ParamDecoder::default();
    let p = d.decode(
        &Fields {
            b0: 124,
            b1: 15,
            b2: 30,
            ..Fields::default()
        },
        true,
    );
    assert!((1..=p.l).all(|k| !p.voiced[k]));
    assert!((1..=p.l).all(|k| p.m[k].is_finite() && p.m[k] > 0.0));
}
