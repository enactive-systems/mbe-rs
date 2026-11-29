//! D-STAR の通しの復号器（`dstar::decoder`）の振る舞い。

use mbe::dstar::decoder::{Decoder, FrameAction, MUTE_AFTER_INVALID, to_ambe2, tone_level_db};
use mbe::dstar::fec::{CHANNEL_BITS, INTERLEAVE, encode};
use mbe::dstar::frame::{Fields, Frame, ToneFields, ToneFormat, pack};
use mbe::dstar::params::ParamConfig;

fn voice(b0: u8, b2: u8) -> [u8; CHANNEL_BITS] {
    encode(
        &Fields {
            b0,
            b1: 12,
            b2,
            b3: 100,
            b4: 40,
            b5: 3,
            b6: 7,
            b7: 2,
            b8: 5,
        }
        .to_bits(),
    )
}

fn rms(x: &[i16; 160]) -> f64 {
    (x.iter().map(|&v| (v as f64).powi(2)).sum::<f64>() / 160.0).sqrt()
}

/// ĉ0 の位置に 4 誤り（訂正不能）を入れる。
fn break_c0(mut ch: [u8; CHANNEL_BITS]) -> [u8; CHANNEL_BITS] {
    let pos: Vec<usize> = (0..CHANNEL_BITS)
        .filter(|&k| INTERLEAVE[k].0 == 0)
        .collect();
    for &p in &pos[..4] {
        ch[p] ^= 1;
    }
    ch
}

#[test]
fn voice_frames_make_sound() {
    let mut d = Decoder::new();
    let mut last = 0.0;
    for _ in 0..10 {
        let o = d.decode_bits(&voice(60, 40));
        assert_eq!(o.action, FrameAction::Normal);
        assert!(o.params.is_some());
        last = rms(&o.pcm);
    }
    assert!(last > 100.0, "rms {last}");
}

#[test]
fn uncorrectable_frames_repeat_then_mute() {
    let mut d = Decoder::new();
    for _ in 0..5 {
        d.decode_bits(&voice(60, 40));
    }
    for i in 1..=6u32 {
        let o = d.decode_bits(&break_c0(voice(60, 40)));
        let want = if i >= MUTE_AFTER_INVALID {
            FrameAction::Mute
        } else {
            FrameAction::Repeat
        };
        assert_eq!(o.action, want, "無効 {i} 枚目");
        if want == FrameAction::Mute {
            assert!(o.pcm.iter().all(|&v| v.abs() <= 5));
        }
    }
    // 有効なフレームで戻る
    assert_eq!(d.decode_bits(&voice(60, 40)).action, FrameAction::Normal);
}

/// ĉ1 の訂正不能（拡張 Golay の 4 誤りの検出）も繰り返しにする（半速度には無い規則）。
#[test]
fn c1_uncorrectable_repeats() {
    let mut d = Decoder::new();
    d.decode_bits(&voice(60, 40));
    let mut ch = voice(60, 40);
    let pos: Vec<usize> = (0..CHANNEL_BITS)
        .filter(|&k| INTERLEAVE[k].0 == 1)
        .collect();
    for &p in &pos[..4] {
        ch[p] ^= 1;
    }
    let o = d.decode_bits(&ch);
    assert_eq!(o.fec.unwrap().uncorrectable, [false, true]);
    assert_eq!(o.action, FrameAction::Repeat);
}

#[test]
fn erasure_and_lost_frames_repeat() {
    let mut d = Decoder::new();
    d.decode_bits(&voice(60, 40));
    let o = d.decode_bits(&encode(&pack(&Frame::Erasure)));
    assert_eq!(o.frame, Frame::Erasure);
    assert_eq!(o.action, FrameAction::Repeat);
    let o = d.decode_lost();
    assert_eq!(o.action, FrameAction::Repeat);
    assert!(o.fec.is_none());
}

#[test]
fn noise_frames_decode_as_unvoiced() {
    let mut d = Decoder::new();
    let o = d.decode_bits(&voice(124, 30));
    assert!(matches!(o.frame, Frame::Noise(_)));
    assert_eq!(o.action, FrameAction::Normal);
    let p = o.params.unwrap();
    assert!((1..=p.l).all(|k| !p.voiced[k]));
}

/// AMBE-1000 の DTMF（D-STAR の既定）: 列 1・行 1 = 「5」= AMBE+2 の番号 133、成分の音量は −32.5 + 24·A/256 dBFS。
#[test]
fn dtmf_tone_frame() {
    let t = ToneFields::Dtmf {
        column: 1,
        row: 1,
        amplitude: 128,
    };
    let a2 = to_ambe2(&t);
    assert_eq!(a2.index, 133);
    let mut d = Decoder::new();
    let o = d.decode_bits(&encode(&pack(&Frame::Tone(t))));
    assert_eq!(o.action, FrameAction::Normal);
    // 2 つの成分（各 −20.5 dBFS の RMS）の和 ≈ −17.5 dBFS
    let o = d.decode_bits(&encode(&pack(&Frame::Tone(t))));
    let db = 20.0 * (rms(&o.pcm) / 32768.0).log10();
    assert!((db + 17.5).abs() < 1.0, "{db} dBFS");
}

/// 周波数 f の正弦波の RMS（dBFS）を最小二乗で。
fn sine_db(x: &[f64], f: f64) -> f64 {
    let w = std::f64::consts::TAU * f / 8000.0;
    let (mut cc, mut ss, mut cs, mut xc, mut xs) = (0.0, 0.0, 0.0, 0.0, 0.0);
    for (i, &v) in x.iter().enumerate() {
        let (s, c) = (w * i as f64).sin_cos();
        cc += c * c;
        ss += s * s;
        cs += c * s;
        xc += v * c;
        xs += v * s;
    }
    let det = cc * ss - cs * cs;
    let (a, b) = ((xc * ss - xs * cs) / det, (xs * cc - xc * cs) / det);
    20.0 * (((a * a + b * b) / 2.0).sqrt() / 32768.0).log10()
}

/// トーンの成分の音量は実チップの式（DTMF −32.5 + 24·A/256、AMBE-2000 の形 −86.8 + 0.354·A dBFS）にちょうど合う
/// （`tone` の AD の段 0.711dB への丸めを戻している）。繰り返しも同じ音量。
#[test]
fn tone_levels_follow_the_chip_formula_exactly() {
    const DTMF_LOW: [f64; 4] = [697.0, 770.0, 852.0, 941.0];
    const DTMF_HIGH: [f64; 4] = [1209.0, 1336.0, 1477.0, 1633.0];
    let run = |fmt: ToneFormat, t: ToneFields, repeat: bool| {
        let mut d = Decoder::with_config(ParamConfig::default(), fmt);
        let mut x = Vec::new();
        for k in 0..6 {
            let o = if repeat && k >= 3 {
                d.decode_lost()
            } else {
                d.decode_bits(&encode(&pack(&Frame::Tone(t))))
            };
            if k >= 1 {
                x.extend(o.pcm.iter().map(|&v| v as f64));
            }
        }
        x
    };
    for amplitude in [0u8, 37, 128, 200] {
        for (column, row) in [(0u8, 0u8), (1, 2), (3, 3)] {
            let t = ToneFields::Dtmf {
                column,
                row,
                amplitude,
            };
            for repeat in [false, true] {
                let x = run(ToneFormat::Ambe1000Dtmf, t, repeat);
                for f in [DTMF_LOW[row as usize], DTMF_HIGH[column as usize]] {
                    let db = sine_db(&x, f);
                    assert!(
                        (db - tone_level_db(&t) as f64).abs() < 0.05,
                        "{t:?} {f}Hz {db:.3} dBFS"
                    );
                }
            }
        }
    }
    // 小さい振幅（A < 80 = −58dBFS 未満）は 16 bit への丸めで 0.3dB ほどずれるので測らない
    for amplitude in [80u8, 100, 160, 220] {
        for index in [5u8, 32, 100] {
            let t = ToneFields::Ambe2000 { index, amplitude };
            let db = sine_db(&run(ToneFormat::Ambe2000, t, false), 31.25 * index as f64);
            assert!(
                (db - tone_level_db(&t) as f64).abs() < 0.05,
                "{t:?} {db:.3} dBFS"
            );
        }
    }
}

#[test]
fn clone_continues_identically() {
    let mut a = Decoder::new();
    for b0 in 40..50 {
        a.decode_bits(&voice(b0, 35));
    }
    let mut b = a.clone();
    for b0 in 50..60 {
        assert_eq!(
            a.decode_bits(&voice(b0, 35)).pcm,
            b.decode_bits(&voice(b0, 35)).pcm
        );
    }
    a.reset();
    let mut c = Decoder::new();
    assert_eq!(
        a.decode_bits(&voice(60, 40)).pcm,
        c.decode_bits(&voice(60, 40)).pcm
    );
}

/// 誤り訂正の無い入口（RATET 0 の 48 ビット）は、誤りの無い 72 ビットと同じ音になる。
#[test]
fn serial_entry_matches_clean_channel() {
    let mut a = Decoder::new();
    let mut b = Decoder::new();
    for b0 in 30..40 {
        let s = Fields {
            b0,
            b1: 15,
            b2: 33,
            ..Fields::default()
        }
        .to_bits();
        assert_eq!(a.decode_serial(&s).pcm, b.decode_bits(&encode(&s)).pcm);
    }
}

/// RATET 0・31 の入口は直列の入口と同じ音になる（チャネルの並びは `tests/dstar_vs_ambeplus.rs` で ambe-plus と照合）。
#[test]
fn r0_and_r31_entries_match_serial() {
    use mbe::dstar::frame::{r0_from_serial, r31_from_serial, spread_2000, squeeze_2000};
    let (mut a, mut b) = (Decoder::new(), Decoder::new());
    let (mut c, mut e) = (Decoder::new_2000(), Decoder::new_2000());
    for b0 in 30..40 {
        let s = Fields {
            b0,
            b1: 15,
            b2: 33,
            b3: 77,
            ..Fields::default()
        }
        .to_bits();
        assert_eq!(
            a.decode_r0(&r0_from_serial(&s)).pcm,
            b.decode_serial(&s).pcm
        );
        let t = squeeze_2000(&s);
        assert_eq!(
            c.decode_r31(&r31_from_serial(&t)).pcm,
            e.decode_serial(&spread_2000(&t)).pcm
        );
    }
}
