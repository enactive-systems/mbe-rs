//! トーンの再生（BABA-1 §7.3、表 9、付属書 J）。

use mbe::FRAME_SAMPLES;
use mbe::halfrate::ToneFields;
use mbe::tone::{ToneSynth, tone_frequencies};

/// 10 フレーム（1600 サンプル、1 ビン = 5 Hz）を作る。
fn ten_frames(index: u8, amplitude: u8) -> Vec<f32> {
    let mut s = ToneSynth::new();
    let t = ToneFields { index, amplitude };
    (0..10)
        .flat_map(|_| s.synthesize(&t).expect("有効な番号").to_vec())
        .collect()
}

/// 試験側で独立に書いた DFT の振幅（k = 0..n/2）。
fn spectrum(x: &[f32]) -> Vec<f64> {
    let n = x.len();
    (0..=n / 2)
        .map(|k| {
            let (mut re, mut im) = (0.0f64, 0.0f64);
            for (i, &v) in x.iter().enumerate() {
                let a = -2.0 * std::f64::consts::PI * (k * i) as f64 / n as f64;
                re += v as f64 * a.cos();
                im += v as f64 * a.sin();
            }
            (re * re + im * im).sqrt()
        })
        .collect()
}

fn bin_of(f: f32) -> i64 {
    (f / 5.0).round() as i64
}

fn rms(x: &[f32]) -> f64 {
    (x.iter().map(|&v| (v as f64).powi(2)).sum::<f64>() / x.len() as f64).sqrt()
}

#[test]
fn single_tone_has_its_frequency() {
    // 表 9: 7〜122 は 31.25·ID、5・6 は 156.25・187.5
    for (id, f) in [(32u8, 1000.0f32), (6, 187.5), (100, 3125.0)] {
        assert_eq!(tone_frequencies(id), Some((f, 0.0)), "ID={id}");
        let sp = spectrum(&ten_frames(id, 100));
        let peak = sp
            .iter()
            .enumerate()
            .max_by(|a, b| a.1.total_cmp(b.1))
            .unwrap()
            .0 as i64;
        assert!(
            (peak - bin_of(f)).abs() <= 1,
            "ID={id}: peak bin {peak}, f={f}"
        );
    }
}

#[test]
fn dtmf_tone_has_both_frequencies() {
    // 129 = DTMF "1" = 1209 / 697
    assert_eq!(tone_frequencies(129), Some((1209.0, 697.0)));
    let sp = spectrum(&ten_frames(129, 100));
    let mut idx: Vec<usize> = (1..sp.len() - 1).collect();
    idx.sort_by(|&a, &b| sp[b].total_cmp(&sp[a]));
    let top: Vec<i64> = idx.iter().take(6).map(|&i| i as i64).collect();
    for f in [1209.0f32, 697.0] {
        assert!(
            top.iter().any(|&k| (k - bin_of(f)).abs() <= 1),
            "{f} Hz が上位に無い: {top:?}"
        );
    }
    // 上位 2 つの山（隣のビンを除く）がこの 2 周波数
    let k1 = idx[0] as i64;
    let k2 = *idx.iter().find(|&&i| (i as i64 - k1).abs() > 2).unwrap() as i64;
    let mut ks = [k1, k2];
    ks.sort();
    assert!((ks[0] - bin_of(697.0)).abs() <= 1 && (ks[1] - bin_of(1209.0)).abs() <= 1);
}

#[test]
fn table_9_spot_checks() {
    assert_eq!(tone_frequencies(5), Some((156.25, 0.0)));
    assert_eq!(tone_frequencies(122), Some((31.25 * 122.0, 0.0)));
    assert_eq!(tone_frequencies(143), Some((1477.0, 941.0)));
    assert_eq!(tone_frequencies(144), Some((1162.0, 820.0)));
    assert_eq!(tone_frequencies(159), Some((1279.0, 820.0)));
    assert_eq!(tone_frequencies(163), Some((490.0, 350.0)));
    for id in [0u8, 4, 123, 127, 164, 254] {
        assert_eq!(tone_frequencies(id), None, "ID={id}");
    }
}

#[test]
fn every_index_is_handled() {
    for id in 0..=255u8 {
        let mut s = ToneSynth::new();
        let r = s.synthesize(&ToneFields {
            index: id,
            amplitude: 127,
        });
        let valid = tone_frequencies(id).is_some() || id == 255;
        match r {
            None => assert!(!valid, "ID={id}"),
            Some(x) => {
                assert!(valid, "ID={id}");
                assert!(x.iter().all(|v| v.is_finite()), "ID={id}");
            }
        }
    }
}

#[test]
fn id_255_is_silent_whatever_the_amplitude() {
    let mut s = ToneSynth::new();
    let x = s
        .synthesize(&ToneFields {
            index: 255,
            amplitude: 127,
        })
        .unwrap();
    assert!(x.iter().all(|&v| v == 0.0));
}

#[test]
fn amplitude_changes_level() {
    // 式 68: M ∝ 10^(0.03555·AD) ⟹ 1 段 0.711 dB（§7.2）
    for (hi, lo) in [(120u8, 60u8), (127, 100), (50, 49)] {
        let a = rms(&ten_frames(32, hi));
        let b = rms(&ten_frames(32, lo));
        let diff = 20.0 * (a / b).log10();
        let want = 20.0 * 0.03555 * (hi - lo) as f64;
        assert!((diff - want).abs() < 0.5, "{hi}/{lo}: {diff} 対 {want}");
    }
}

#[test]
fn phase_is_continuous_across_frames() {
    // 隣のフレームの境目で波形が飛ばない（1 サンプルの差が振幅 × 2π f/fs 程度に収まる）
    let x = ten_frames(32, 100);
    let peak = x.iter().fold(0.0f32, |m, &v| m.max(v.abs()));
    let max_step = x
        .windows(2)
        .map(|w| (w[1] - w[0]).abs())
        .fold(0.0f32, f32::max);
    assert!(max_step < peak * 2.0 * std::f32::consts::PI * 1000.0 / 8000.0 * 1.05);
    assert_eq!(x.len(), 10 * FRAME_SAMPLES);
}
