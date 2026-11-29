//! AMBE+ 4000 の通しの復号器（`ambeplus::decoder`、課題 A2: 前半・後半の合成、繰り返し・消音）。
use mbe::ambeplus::decoder::{Decoder, FrameAction, MUTE_AFTER_INVALID, is_valid};
use mbe::ambeplus::fec;
use mbe::ambeplus::frame::Fields;
use mbe::ambeplus::params::{GainMode, ParamDecoder};
use mbe::enhance::enhance;
use mbe::synth::{Synth, to_pcm};

fn fields(b0: u8) -> Fields {
    Fields {
        b0,
        b1: 0b111100,
        b2: 40,
        b3: 100,
        b4: 50,
        hoc: [3, 7, 11, 13],
        interp: 2,
        l2_gain: 5,
        l2_vq: 20,
        l2x: [1, 2, 3],
        l2x_bit: 1,
    }
}

fn bytes(f: &Fields) -> [u8; 16] {
    fec::bytes_from_bits(&fec::encode(&f.to_bits()))
}

fn rms_db(x: &[i16]) -> f64 {
    let e = x.iter().map(|&v| (v as f64).powi(2)).sum::<f64>() / x.len() as f64;
    10.0 * e.max(1e-12).log10()
}

/// 復号器の出力 = 前半・後半それぞれに強調を掛けた値を `Synth::synthesize_halves` に通したもの（文書どおりの組み立て）。
#[test]
fn output_is_halves_synthesis_of_enhanced_params() {
    let mut dec = Decoder::new(GainMode::Absolute);
    let mut pd = ParamDecoder::new(GainMode::Absolute);
    let mut syn = Synth::new();
    for k in 0..12u8 {
        let f = fields(40 + 3 * (k % 5));
        let out = dec.decode_bytes(&bytes(&f));
        assert_eq!(out.action, FrameAction::Normal);
        let fp = pd.decode(&f, false);
        let (mut a, mut b) = (fp.first_half.clone(), fp.second_half.clone());
        enhance(&mut a);
        enhance(&mut b);
        assert_eq!(
            out.pcm,
            to_pcm(&syn.synthesize_halves(&a, &b)),
            "フレーム {k}"
        );
        assert_eq!(out.synthesized[0].m, a.m);
        assert_eq!(out.synthesized[1].m, b.m);
    }
}

/// 前半だけに入る欄（第 2 層の続き、ビット 66–78）を変えると、出力の両方の半分が変わる
/// （0..80 は前の後半 → 前半、80..160 は前半 → 後半へ移るので、前半の値は両方の半分に効く）。
#[test]
fn first_half_fields_affect_both_output_halves() {
    let run = |l2x: [u8; 3]| {
        let mut dec = Decoder::new(GainMode::Absolute);
        let mut last = [0i16; 160];
        for k in 0..10 {
            let mut f = fields(50);
            if k == 9 {
                f.l2x = l2x;
            }
            last = dec.decode_bytes(&bytes(&f)).pcm;
        }
        last
    };
    let (a, b) = (run([1, 2, 3]), run([9, 14, 7]));
    let diff = |r: std::ops::Range<usize>| {
        let d: Vec<i16> = r.clone().map(|i| a[i].saturating_sub(b[i])).collect();
        rms_db(&d) - rms_db(&a[r])
    };
    assert!(diff(0..80) > -30.0, "前半 {}", diff(0..80));
    assert!(diff(80..160) > -30.0, "後半 {}", diff(80..160));
}

/// 無効が続くと: 3 枚は前のフレームの後半の値を前半・後半に置いて繰り返し（前半だけの補正が抜けるぶん小さくなりうる。このフレームでは
/// 第 2 層の前半の利得が +1.5dB なので、同じフレームが続いたときより数 dB 小さい）、4 枚目は前半で繰り返しの値、
/// 後半で振幅 0 へ移り（窓の重ね合わせはサンプル 145、低い高調波の振幅の線形補間は 160 で 0）、5 枚目からは快適雑音（[−5, 5]）だけ。
/// ambe-plus の `decode_r26_erased` の測定（3 枚 +0.2〜+0.4dB、4 枚目 −3.2dB、5 枚目 −28.7dB、以後は無音）と同じ形。
#[test]
fn repeat_three_times_then_fade_and_mute() {
    let mut dec = Decoder::new(GainMode::Absolute);
    let f = Fields {
        b2: 30,
        ..fields(60)
    };
    let mut steady = vec![];
    for k in 0..24 {
        let o = dec.decode_bytes(&bytes(&f)).pcm;
        if k >= 16 {
            steady.extend_from_slice(&o);
        }
    }
    let base = rms_db(&steady);
    assert!(base > 40.0, "基準の音量 {base}");
    let last = dec.decode_bytes(&bytes(&f)).synthesized[1].clone();
    let mut rep = vec![];
    for k in 1..=7u32 {
        let o = dec.decode_lost();
        match k {
            1..=3 => {
                assert_eq!(o.action, FrameAction::Repeat);
                assert_eq!(o.synthesized[0].m, last.m);
                assert_eq!(o.synthesized[1].m, last.m);
                rep.extend_from_slice(&o.pcm);
            }
            _ => {
                assert_eq!(o.action, FrameAction::Mute);
                assert!(k >= MUTE_AFTER_INVALID);
                if k == MUTE_AFTER_INVALID {
                    let (h0, h1) = (rms_db(&o.pcm[..80]), rms_db(&o.pcm[80..]));
                    assert!(h1 < h0 - 3.0, "{k} 枚目の前半 {h0:.1}dB 後半 {h1:.1}dB");
                    // 低い高調波（式 134〜138）は振幅を線形に補間するので 160 で 0、ほかはサンプル 145 で 0
                    let tail = rms_db(&o.pcm[150..]) - base;
                    assert!(tail < -12.0, "{k} 枚目の末尾 {tail:+.1}dB");
                } else {
                    assert!(
                        o.pcm.iter().all(|&v| v.abs() <= 5),
                        "{k} 枚目は快適雑音だけ"
                    );
                }
            }
        }
    }
    let lv = rms_db(&rep) - base;
    assert!(lv < 0.5 && lv > -6.0, "繰り返し 3 枚の音量 {lv:+.2}dB");
    // 有効なフレームが来たら音が戻る
    let back = dec.decode_bytes(&bytes(&f));
    assert_eq!(back.action, FrameAction::Normal);
    let mut again = vec![];
    for k in 0..12 {
        let o = dec.decode_bytes(&bytes(&f)).pcm;
        if k >= 4 {
            again.extend_from_slice(&o);
        }
    }
    let lv = rms_db(&again) - base;
    assert!(lv.abs() < 1.5, "戻った後 {lv:+.2}dB");
}

/// 復号器を複製すると同じ出力が続く。
#[test]
fn decoder_clone_continues_identically() {
    let mut a = Decoder::new(GainMode::Differential);
    for k in 0..7u8 {
        a.decode_bytes(&bytes(&fields(30 + k)));
    }
    let mut b = a.clone();
    for k in 0..7u8 {
        let x = bytes(&fields(70 - k));
        assert_eq!(a.decode_bytes(&x).pcm, b.decode_bytes(&x).pcm);
        if k == 3 {
            assert_eq!(a.decode_lost().pcm, b.decode_lost().pcm);
        }
    }
}

/// 既定の復号器は利得の絶対値の読み（T79 の経路が `Decoder::default()` を使う）。
#[test]
fn default_decoder_is_absolute_gain() {
    assert_eq!(Decoder::default().gain_mode(), GainMode::Absolute);
    let mut a = Decoder::default();
    let mut b = Decoder::new(GainMode::Absolute);
    for b0 in [10u8, 40, 80, 120] {
        let f = bytes(&fields(b0));
        assert_eq!(a.decode_bytes(&f).pcm, b.decode_bytes(&f).pcm, "b0 {b0}");
    }
}

/// `is_valid` は復号器が有効と扱うフレームと一致する（訂正数 ≤ 3 かつ消失でない）。
#[test]
fn is_valid_matches_decoder_action() {
    let mut d = Decoder::default();
    for b0 in [10u8, 80, 125, 127] {
        let mut ch = fec::encode(&fields(b0).to_bits());
        for flips in 0..6usize {
            for k in 0..flips {
                ch[(k * 7) % 84] ^= 1;
            }
            let f = fec::decode(&ch);
            let out = d.decode_speech(f);
            assert_eq!(
                is_valid(&f),
                out.action == FrameAction::Normal,
                "b0 {b0} flips {flips}"
            );
            for k in 0..flips {
                ch[(k * 7) % 84] ^= 1;
            }
        }
    }
}
