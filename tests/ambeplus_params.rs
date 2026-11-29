//! AMBE+ 4000 のパラメータ（`ambeplus::params`）と表（`tables::ambeplus`）。
// ビットの位置・高調波の番号を添字のまま書くため、添字のループの lint は外す
#![allow(clippy::needless_range_loop)]
use mbe::ambeplus::frame::Fields;
use mbe::ambeplus::params::{self, GainMode, ParamDecoder};
use mbe::tables::{ambeplus as ap, halfrate as hr};

fn fields() -> Fields {
    Fields {
        b0: 50,
        b1: 0b110000,
        b2: 40,
        b3: 100,
        b4: 50,
        hoc: [3, 7, 11, 13],
        interp: 1,
        l2_gain: 4,
        l2_vq: 20,
        l2x: [1, 2, 3],
        l2x_bit: 1,
    }
}

#[test]
fn pitch_law() {
    let (f0, w0, l) = params::pitch(0);
    assert!((f0 - 2f32.powf(-4.258322)).abs() < 1e-7);
    assert!((w0 - 2.0 * std::f32::consts::PI * f0).abs() < 1e-6);
    assert_eq!(l, 9);
    assert_eq!(params::pitch(124).2, 56);
    let mut prev = 0;
    for b0 in 0..=124u8 {
        let (f0, _, l) = params::pitch(b0);
        assert!(l >= prev && (9..=56).contains(&l));
        assert!((l as f32) * f0 <= 0.4725 + 1e-6);
        prev = l;
    }
}

#[test]
fn six_band_voicing_map() {
    // 500Hz 幅の 8 帯 → 6 帯域 {0,1,1,2,3,4,4,5}。f0 = 100Hz の高調波 l は帯 ⌊l/5⌋（l·100Hz / 500Hz）
    let f0 = 100.0 / 8000.0;
    for flag in 0..6 {
        let b1 = 1u8 << (5 - flag);
        let v = params::voicing(b1, f0, 39);
        for l in 1..=39 {
            let band = (l as f32 * 16.0 * f0) as usize;
            let map = [0, 1, 1, 2, 3, 4, 4, 5][band.min(7)];
            assert_eq!(v[l], map == flag, "旗 {flag} の高調波 {l}");
        }
    }
}

/// 背景雑音は全帯域が無声。
#[test]
fn noise_frame_is_all_unvoiced() {
    let mut d = ParamDecoder::new(GainMode::Absolute);
    let f = Fields {
        b1: 0x3f,
        ..fields()
    };
    let p = d.decode(&f, true);
    assert!(p.memory.voiced.iter().all(|&v| !v));
    let p = d.decode(&f, false);
    assert!(p.memory.voiced[1..=p.memory.l].iter().all(|&v| v));
}

/// 利得: 絶対値は AP_GAIN64/2048、差分は同じフレームが続くと絶対値へ収束する（γ = g/4096 + 0.5 γ(−1) の定常値 g/2048）。
#[test]
fn gain_modes() {
    let f = fields();
    let g = ap::AP_GAIN64[f.b2 as usize] as f32 / 2048.0;
    let mut abs = ParamDecoder::new(GainMode::Absolute);
    let mut dif = ParamDecoder::new(GainMode::Differential);
    assert!((abs.decode(&f, false).memory.gamma - g).abs() < 1e-6);
    let first = dif.decode(&f, false).memory.gamma;
    assert!((first - g / 2.0).abs() < 1e-6);
    let mut last = first;
    for _ in 0..30 {
        last = dif.decode(&f, false).memory.gamma;
    }
    assert!((last - g).abs() < 1e-4);
}

/// 同じフレームが続くと記憶が定常になり、前半の包絡の「前と今の平均」は今の包絡に一致する ⟹ 前半と記憶の差は補正だけ。
/// 補間の番号 1（a = −512/4096、g = 0）では補間の項も 0。
#[test]
fn refinements_stay_out_of_memory() {
    let f = fields();
    let mut d = ParamDecoder::new(GainMode::Absolute);
    let mut p = d.decode(&f, false);
    for _ in 0..200 {
        p = d.decode(&f, false);
    }
    // 記憶は補正の欄に依らない
    let mut d2 = ParamDecoder::new(GainMode::Absolute);
    let g = Fields {
        interp: 2,
        l2_gain: 7,
        l2_vq: 99,
        l2x: [9, 9, 9],
        l2x_bit: 0,
        ..f
    };
    let mut p2 = d2.decode(&g, false);
    for _ in 0..200 {
        p2 = d2.decode(&g, false);
    }
    let l = p.memory.l;
    for i in 1..=l {
        assert!((p.memory.log2_m[i] - p2.memory.log2_m[i]).abs() < 1e-5);
    }
    // 後半 − 記憶 = 第 2 層（後半）の項: 番号 g = 4 の利得 AP4_L2_GAIN_B[4]/2048 の平均値（DCT の項は平均 0 ではないので和で見ない）
    // ここでは補正の欄だけを変えた 2 つの後半の差が、利得の項の差と VQ の差の和になることを見る。
    let diff_mean: f32 = (1..=l)
        .map(|i| p2.second_half.log2_m[i] - p.second_half.log2_m[i])
        .sum::<f32>()
        / l as f32;
    let gain_diff = (ap::AP4_L2_GAIN_B[7] - ap::AP4_L2_GAIN_B[4]) as f32 / 2048.0;
    // VQ の DCT 係数 1..10 は l について平均すると小さい（厳密に 0 ではない）
    assert!(
        (diff_mean - gain_diff).abs() < 0.15,
        "{diff_mean} {gain_diff}"
    );
    // 前半: 定常で平均 = 今なので、前半 − 記憶 = 補間の g + 第 2 層（前半）+ 続き。番号 1 の補間は 0。
    let d_first: f32 = (1..=l)
        .map(|i| p.first_half.log2_m[i] - p.memory.log2_m[i])
        .sum::<f32>()
        / l as f32;
    let g_first = ap::AP4_L2_GAIN[4] as f32 / 2048.0;
    assert!((d_first - g_first).abs() < 0.3, "{d_first} {g_first}");
}

/// 表: mbelib の AmbePlusLmprbl は AMBE+2 の付属書 C（halfrate の LMPRBL）と全行一致。
/// AP_GAIN64 は単調非減少（チップで測った利得）。高次係数は 4 冊 × 32 個。
#[test]
fn tables_sanity() {
    assert_eq!(ap::LMPRBL, hr::LMPRBL);
    for w in ap::AP_GAIN64.windows(2) {
        assert!(w[0] <= w[1]);
    }
    for l in 9..=56 {
        assert_eq!(ap::LMPRBL[l].iter().map(|&v| v as usize).sum::<usize>(), l);
    }
    assert_eq!(ap::AP4_HOC.len(), 4);
    assert_eq!(ap::AP4_HOC[0].len(), 32);
}

/// AMBE+2 の復号は共有した関数で変わっていない（半速度のパラメータの試験は別ファイルにあり、ここでは記憶の初期値で 1 枚だけ見る）。
#[test]
fn halfrate_still_decodes() {
    let mut d = mbe::halfrate::params::ParamDecoder::new();
    let p = d.decode_voice(&mbe::halfrate::VoiceFields {
        b: [10, 3, 4, 100, 50, 3, 2, 1, 1],
    });
    assert_eq!(p.l, hr::L_TABLE[10] as usize);
    assert!(p.log2_m[1..=p.l].iter().all(|v| v.is_finite()));
}

/// 前半フレームのピッチ（第 3 期 課題 H）: 前と今の幾何平均（b0 の平均）で、L・有声/無声もそのピッチから。
/// 最初のフレーム（前が無い）と同じピッチが続くときは今の値そのもの（包絡の写しも恒等）。
#[test]
fn first_half_pitch_is_the_geometric_mean() {
    let mut d = ParamDecoder::new(GainMode::Absolute);
    let a = Fields { b0: 30, ..fields() };
    let b = Fields { b0: 10, ..fields() };
    // 最初のフレーム: 前が無いので今のピッチ
    let p = d.decode(&a, false);
    assert_eq!(p.first_half.w0, p.second_half.w0);
    assert_eq!(p.first_half.l, p.second_half.l);
    // 同じピッチが続く: 前半も今のピッチ、包絡は従来の式（前と今の平均 + 補正）と同じ格子
    let p = d.decode(&a, false);
    assert_eq!(p.first_half.w0, p.second_half.w0);
    assert_eq!(p.first_half.l, p.second_half.l);
    // 切り替え: 前半 = 幾何平均 = b0 の平均（20）のピッチ則、後半 = 今
    let q = d.decode(&b, false);
    let (_, w_mid, l_mid) = params::pitch(20);
    let (_, w_b, l_b) = params::pitch(10);
    assert!((q.first_half.w0 - w_mid).abs() < 1e-6);
    assert_eq!(q.first_half.l, l_mid);
    assert_eq!(q.second_half.w0, w_b);
    assert_eq!(q.second_half.l, l_b);
    let (wa, wb) = (params::pitch(30).1, params::pitch(10).1);
    assert!((q.first_half.w0 - (wa * wb).sqrt()).abs() < 1e-5);
    // 前半の有声/無声は前半のピッチの帯の割り当て（b1 = 0b110000: 帯 0・1 が有声 ⟹ 1000Hz 未満）
    let f0_mid = w_mid / (2.0 * std::f32::consts::PI);
    for l in 1..=q.first_half.l {
        let band = (l as f32 * 16.0 * f0_mid) as usize;
        assert_eq!(q.first_half.voiced[l], band < 3, "l = {l}");
    }
    // 前半の振幅は前半の L の範囲だけ（それより上は 0）・有限
    assert!(
        q.first_half.m[1..=l_mid]
            .iter()
            .all(|v| v.is_finite() && *v > 0.0)
    );
    assert!(q.first_half.m[l_mid + 1..].iter().all(|&v| v == 0.0));
}
