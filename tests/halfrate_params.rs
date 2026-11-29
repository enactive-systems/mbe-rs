//! 半速度のパラメータの復号（BABA-1 §4.1、§4.2、§4.4）。

use mbe::halfrate::VoiceFields;
use mbe::halfrate::params::{ParamDecoder, w0_from_b0};
use mbe::tables::halfrate::*;
use mbe::{MAX_L, MbeParams, ParamKind};

const TAU: f32 = 2.0 * std::f32::consts::PI;

fn fields(b: [u16; 9]) -> VoiceFields {
    VoiceFields { b }
}

/// 各欄の最大値（B_WIDTHS から。b0 は音声の上限 119）。
fn max_fields(b0: u16) -> VoiceFields {
    let mut b = [0u16; 9];
    for (i, &w) in mbe::halfrate::B_WIDTHS.iter().enumerate() {
        b[i] = (1u16 << w) - 1;
    }
    b[0] = b0;
    fields(b)
}

fn assert_finite(p: &MbeParams) {
    assert!(p.w0.is_finite() && p.gamma.is_finite());
    for l in 1..=p.l {
        assert!(p.log2_m[l].is_finite(), "log2_m[{l}]");
        assert!(p.m[l].is_finite() && p.m[l] >= 0.0, "m[{l}]");
    }
}

#[test]
fn pitch_and_l_follow_annex_a() {
    for b0 in [0u16, 60, 119] {
        let mut d = ParamDecoder::new();
        let p = d.decode_voice(&fields([b0, 0, 0, 0, 0, 0, 0, 0, 0]));
        assert_eq!(p.kind, ParamKind::Voice);
        let want = TAU * W0_TABLE[b0 as usize];
        assert!(
            (p.w0 - want).abs() < 1e-6,
            "b0={b0} w0={} want={want}",
            p.w0
        );
        assert!((w0_from_b0(b0 as usize) - want).abs() < 1e-6);
        assert_eq!(p.l, L_TABLE[b0 as usize] as usize, "b0={b0}");
    }
}

#[test]
fn gain_uses_half_of_previous() {
    for b2 in [0u16, 7, 31] {
        let mut d = ParamDecoder::new();
        let f = fields([40, 3, b2, 100, 50, 10, 5, 5, 2]);
        let g0 = d.decode_voice(&f).gamma;
        // γ̃(−1) の初期値は 0（式 26 の下）
        assert!((g0 - DG[b2 as usize]).abs() < 1e-6);
        let g1 = d.decode_voice(&f).gamma;
        assert!((g1 - (DG[b2 as usize] + 0.5 * g0)).abs() < 1e-6, "b2={b2}");
    }
}

#[test]
fn all_fields_at_extremes_are_finite() {
    for b0 in [0u16, 119] {
        for all_max in [false, true] {
            let f = if all_max {
                max_fields(b0)
            } else {
                fields([b0, 0, 0, 0, 0, 0, 0, 0, 0])
            };
            let mut d = ParamDecoder::new();
            for _ in 0..3 {
                let p = d.decode_voice(&f);
                assert!((1..=MAX_L).contains(&p.l));
                assert_finite(&p);
            }
        }
    }
    // L が最小 → 最大 → 最小と跳ぶ列でも予測の添字が範囲内に収まる（式 44・45）
    let mut d = ParamDecoder::new();
    for b0 in [0u16, 119, 0, 119, 60] {
        assert_finite(&d.decode_voice(&max_fields(b0)));
    }
}

/// 同じ欄のフレームを繰り返すと、予測（式 43、係数 0.65 < 1）が縮小写像なので Λ̃l が固定点に収束する。
/// （残差 T̃l が 0 なのではなく、同じ残差が毎回足される。）
#[test]
fn repeated_fields_converge() {
    let f = fields([60, 5, 20, 300, 64, 16, 8, 8, 4]);
    let mut d = ParamDecoder::new();
    let mut last = d.decode_voice(&f);
    let mut prev = last.clone();
    for _ in 1..50 {
        prev = last;
        last = d.decode_voice(&f);
    }
    for l in 1..=last.l {
        assert!(
            (last.log2_m[l] - prev.log2_m[l]).abs() < 1e-4,
            "l={l} {} {}",
            last.log2_m[l],
            prev.log2_m[l]
        );
    }
}

/// 式 42・43 から、Λ̃l(0) の平均は予測の項と残差の平均が打ち消し合って γ̃(0) − 0.5 log2 L̃ になる。
#[test]
fn mean_log_amplitude_matches_gain() {
    let mut d = ParamDecoder::new();
    for (i, b0) in [0u16, 30, 119, 77, 5].into_iter().enumerate() {
        let f = fields([
            b0,
            (i * 3) as u16,
            (i * 6) as u16,
            (i * 97) as u16,
            (i * 25) as u16,
            7,
            3,
            11,
            5,
        ]);
        let p = d.decode_voice(&f);
        let mean: f32 = (1..=p.l).map(|l| p.log2_m[l]).sum::<f32>() / p.l as f32;
        let want = p.gamma - 0.5 * (p.l as f32).log2();
        assert!(
            (mean - want).abs() < 1e-4,
            "b0={b0} mean={mean} want={want}"
        );
    }
}

/// 式 7（j_l = ⌊16 l ω0 / 2π⌋）と式 46。
#[test]
fn voicing_and_linear_amplitudes_follow_eq_7_and_46() {
    for b1 in [0u16, 2, 8, 14, 16] {
        for b0 in [0u16, 50, 119] {
            let mut d = ParamDecoder::new();
            let p = d.decode_voice(&fields([b0, b1, 10, 0, 0, 0, 0, 0, 0]));
            let f0 = W0_TABLE[b0 as usize];
            for l in 1..=p.l {
                let j = ((l as f32) * 16.0 * f0) as usize;
                assert!(j < 8);
                assert_eq!(
                    p.voiced[l],
                    VUV[b1 as usize][j] == 1,
                    "b0={b0} b1={b1} l={l}"
                );
                let e = (0.693f32 * p.log2_m[l]).exp();
                let want = if p.voiced[l] {
                    e
                } else {
                    0.2046 / p.w0.sqrt() * e
                };
                assert!((p.m[l] - want).abs() <= 1e-5 * want.max(1.0), "l={l}");
            }
        }
    }
}

/// 無音フレーム（§4.1 式 1〜3）は §4.4 で振幅を復号するが、予測の記憶と γ̃(−1) は更新しない（§4.3 末尾・式 26）。
#[test]
fn silence_decodes_amplitudes_without_touching_memory() {
    let a = fields([40, 3, 12, 100, 50, 10, 5, 5, 2]);
    let b = fields([90, 9, 20, 400, 3, 30, 15, 1, 7]);
    let s = fields([124, 0, 5, 77, 66, 4, 3, 2, 1]);

    let mut ref_d = ParamDecoder::new();
    ref_d.decode_voice(&a);
    let want = ref_d.decode_voice(&b);

    let mut d = ParamDecoder::new();
    let pa = d.decode_voice(&a);
    let sil = d.decode_silence(&s);
    assert_eq!(sil.kind, ParamKind::Silence);
    assert_eq!(sil.l, 14);
    assert!((sil.w0 - TAU / 32.0).abs() < 1e-7);
    assert!(sil.voiced[1..=14].iter().all(|&v| !v));
    assert!((sil.gamma - (DG[5] + 0.5 * pa.gamma)).abs() < 1e-6);
    assert_finite(&sil);
    assert_eq!(d.previous().kind, ParamKind::Voice);
    assert!((d.previous().gamma - pa.gamma).abs() < 1e-7);
    let got = d.decode_voice(&b);
    assert!((got.gamma - want.gamma).abs() < 1e-6);
    for l in 1..=want.l {
        assert!((got.log2_m[l] - want.log2_m[l]).abs() < 1e-6);
    }
}

#[test]
fn previous_is_the_last_voice_frame() {
    let mut d = ParamDecoder::new();
    // 初期値は無音（音声フレームがまだ無い）
    assert_eq!(d.previous().kind, ParamKind::Silence);
    let p = d.decode_voice(&fields([33, 4, 9, 12, 34, 5, 6, 7, 1]));
    let q = d.previous();
    assert_eq!(q.l, p.l);
    assert_eq!(q.w0, p.w0);
    assert_eq!(&q.log2_m[..], &p.log2_m[..]);
}

/// 付属書 C のブロック長は合計が L になる。
#[test]
fn annex_c_block_lengths_sum_to_l() {
    for (l, row) in LMPRBL.iter().enumerate().skip(9) {
        let s: usize = row.iter().map(|&j| j as usize).sum();
        assert_eq!(s, l, "L={l}");
    }
    assert_eq!(LMPRBL.len(), MAX_L + 1);
}
