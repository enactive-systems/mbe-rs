//! 実チップ（DVSI AMBE-3000）の参照データとの比べ合わせ（`#[ignore]`）。
//!
//! 素材は greyfoxsolid/vocoder の `test/refframes`（GPL のリポジトリ同梱のデータ。コミットしない。コードは読まない）。
//! 実行: `MBE_DSTAR_REF=<.../vocoder/test/refframes> cargo test -p mbe --test dstar_vs_chip -- --ignored --nocapture`
//! 合格線の決め方（2026-11-21 の最初の測定を見てから決めた。PROVENANCE 第 2 期 課題 D）:
//! - 誤り訂正: チップの出力 6955 枚がすべて ĉ0・ĉ1 の誤り 0（並びの導出に使った素材なので自己整合。並びを壊していないことの回帰）。
//! - 高調波の本数: 全 120 コードでチップの測定と一致。
//! - 音量: 実チップが復号したフレームごとの音量との差が、平均 ±0.6dB 以内・標準偏差 2.0dB 未満・相関 0.98 以上
//!   （greyfox が自分の復号器で出した −0.6dB / 3.08dB を下回る）。比べるフレームは音声（b0 < 124）かつチップの音量が最大 − 40dB 以上。
#[path = "support/dstar_ref.rs"]
mod dstar_ref;

use mbe::dstar::decoder::Decoder;
use mbe::dstar::fec::decode_bytes;
use mbe::dstar::frame::{Rate, ToneFormat};
use mbe::dstar::params::{GainMode, LRule, ParamConfig, PitchLaw, chip_l, f0_of};
use mbe::tables::dstar::L_TABLE_MBELIB;

fn dir() -> std::path::PathBuf {
    dstar_ref::ref_dir().expect("MBE_DSTAR_REF に refframes の場所を渡す")
}

const CHIP_FRAMES: [&str; 4] = [
    "dstar_en_US_ircddbgateway.ambe",
    "dstar_male_harvard_chip.ambe",
    "dstar_female_harvard_chip.ambe",
    "dstar_chip_harmonic_probe.ambe",
];

#[test]
#[ignore]
fn chip_frames_decode_without_errors() {
    let mut n = 0;
    for name in CHIP_FRAMES {
        for f in dstar_ref::read_ambe(&dir().join(name)) {
            let r = decode_bytes(&f);
            assert_eq!(r.errors, [0, 0], "{name}");
            assert_eq!(r.uncorrectable, [false, false], "{name}");
            n += 1;
        }
    }
    println!("誤り 0 のフレーム {n}");
    assert_eq!(n, 2970 + 485 + 500 + 3000);
}

#[test]
#[ignore]
fn harmonic_count_matches_chip_for_all_120_codes() {
    let rows = dstar_ref::read_numbers(&dir().join("dstar_chip_harmonics.txt"));
    assert_eq!(rows.len(), 120);
    let (mut chip_bad, mut mbelib_bad, mut ambeplus_bad) = (0, 0, 0);
    for r in &rows {
        let (b0, l) = (r[0] as u8, r[1] as usize);
        chip_bad += usize::from(chip_l(f0_of(b0, PitchLaw::Chip, Rate::R2400)) != l);
        ambeplus_bad += usize::from(chip_l(f0_of(b0, PitchLaw::AmbePlus, Rate::R2400)) != l);
        mbelib_bad += usize::from(L_TABLE_MBELIB[b0 as usize] as usize != l);
    }
    println!(
        "L の不一致: チップの則 {chip_bad} / ambe2-c のピッチ + チップの L の則 {ambeplus_bad} / mbelib の表 {mbelib_bad}（120 コード中）"
    );
    assert_eq!(chip_bad, 0);
}

/// 1 つの設定で ircDDBGateway の素材を復号し、チップの音量と比べた (n, 平均の差, 標準偏差, 相関) をラグ 0 で返す。
fn level_stats(cfg: ParamConfig) -> (usize, f64, f64, f64) {
    let frames = dstar_ref::read_ambe(&dir().join("dstar_en_US_ircddbgateway.ambe"));
    let chip: Vec<f64> = dstar_ref::read_numbers(&dir().join("dstar_en_US_chip_level_db.txt"))
        .into_iter()
        .map(|r| r[0])
        .collect();
    assert_eq!(frames.len(), chip.len());
    let top = chip.iter().cloned().fold(f64::MIN, f64::max);
    let mut dec = Decoder::with_config(cfg, ToneFormat::default());
    let (mut xs, mut ys) = (Vec::new(), Vec::new());
    for (f, &c) in frames.iter().zip(chip.iter()) {
        let o = dec.decode_bytes(f);
        if o.fields.b0 < 124 && c >= top - 40.0 {
            xs.push(dstar_ref::level_dbfs(&o.pcm));
            ys.push(c);
        }
    }
    let n = xs.len() as f64;
    let d: Vec<f64> = xs.iter().zip(&ys).map(|(x, y)| x - y).collect();
    let mean = d.iter().sum::<f64>() / n;
    let sd = (d.iter().map(|v| (v - mean).powi(2)).sum::<f64>() / n).sqrt();
    let (mx, my) = (xs.iter().sum::<f64>() / n, ys.iter().sum::<f64>() / n);
    let cov: f64 = xs.iter().zip(&ys).map(|(x, y)| (x - mx) * (y - my)).sum();
    let vx: f64 = xs.iter().map(|x| (x - mx).powi(2)).sum();
    let vy: f64 = ys.iter().map(|y| (y - my).powi(2)).sum();
    (xs.len(), mean, sd, cov / (vx * vy).sqrt())
}

#[test]
#[ignore]
fn frame_level_tracks_chip() {
    let base = ParamConfig::default();
    let cases = [
        ("既定（絶対値・チップの則）", base),
        (
            "差分 Dg + 0.5γ",
            ParamConfig {
                gain: GainMode::Differential,
                ..base
            },
        ),
        (
            "差分 AP_GAIN64/2",
            ParamConfig {
                gain: GainMode::DifferentialApGain,
                ..base
            },
        ),
        (
            "ambe2-c のピッチ則",
            ParamConfig {
                pitch: PitchLaw::AmbePlus,
                ..base
            },
        ),
        (
            "mbelib の L の表",
            ParamConfig {
                l_rule: LRule::Mbelib,
                ..base
            },
        ),
    ];
    let mut res = Vec::new();
    for (name, cfg) in cases {
        let (n, mean, sd, r) = level_stats(cfg);
        println!("{name}: n {n} 平均の差 {mean:+.2}dB 標準偏差 {sd:.2}dB 相関 {r:.4}");
        res.push((mean, sd, r));
    }
    let (mean, sd, r) = res[0];
    assert!(mean.abs() <= 0.6, "平均の差 {mean}");
    assert!(sd < 2.0, "標準偏差 {sd}");
    assert!(r >= 0.98, "相関 {r}");
    // 差分の読みはチップに合わない（既定を絶対値にした根拠の回帰）
    assert!(res[1].1 > 2.0 * sd && res[2].1 > 2.0 * sd);
}

/// 並びの導出の手順 1 の再現: 音声のフレーム（3955 枚）の 72 ビットの列の GF(2) の線形関係（定数項つき）はちょうど 12 本で、
/// `INTERLEAVE` から作った ĉ0 のパリティ検査 12 本がすべて成り立つ（⟹ 関係はこの 12 本で尽きる）。
#[test]
#[ignore]
fn linear_relations_of_chip_frames_are_exactly_the_c0_checks() {
    use mbe::dstar::fec::{CHANNEL_BITS, INTERLEAVE, bits_from_bytes};
    use mbe::fec::golay::golay24_encode;
    let mut rows: Vec<u128> = Vec::new();
    for name in &CHIP_FRAMES[..3] {
        for f in dstar_ref::read_ambe(&dir().join(name)) {
            let b = bits_from_bytes(&f);
            let mut v = 1u128 << CHANNEL_BITS; // 定数項
            for (k, &x) in b.iter().enumerate() {
                v |= u128::from(x) << k;
            }
            rows.push(v);
        }
    }
    // 行の空間の階数（ガウスの消去）
    let mut basis: Vec<u128> = Vec::new();
    for mut r in rows.iter().copied() {
        for &b in &basis {
            let top = 127 - b.leading_zeros();
            if (r >> top) & 1 == 1 {
                r ^= b;
            }
        }
        if r != 0 {
            basis.push(r);
            basis.sort_by(|a, b| b.cmp(a));
        }
    }
    let nullity = CHANNEL_BITS + 1 - basis.len();
    println!(
        "フレーム {}・階数 {}・線形関係 {}",
        rows.len(),
        basis.len(),
        nullity
    );
    assert_eq!(nullity, 12);
    // ĉ0 のパリティ検査: 語のビット r（0..12）= データビットの G24 の列の和
    for r in 0..12 {
        let mut check = 0u128;
        for (k, &(v, idx)) in INTERLEAVE.iter().enumerate() {
            if v != 0 {
                continue;
            }
            let i = idx as usize;
            let used = if i == r {
                true
            } else if i >= 12 {
                (golay24_encode(1 << (i - 12)) >> r) & 1 == 1
            } else {
                false
            };
            if used {
                check |= 1u128 << k;
            }
        }
        for &row in &rows {
            assert_eq!((row & check).count_ones() % 2, 0, "ĉ0 の検査 {r}");
        }
    }
}

/// 手順 2・3 の再現: 高調波のプローブは 25 枚ずつ b0 = 0..119 と読め、ほかの欄は一定（全有声 b1 = 15）。
#[test]
#[ignore]
fn harmonic_probe_reads_as_a_b0_sweep() {
    let frames = dstar_ref::read_ambe(&dir().join("dstar_chip_harmonic_probe.ambe"));
    assert_eq!(frames.len(), 3000);
    let first = mbe::dstar::frame::Fields::from_bits(&decode_bytes(&frames[0]).speech);
    for (i, f) in frames.iter().enumerate() {
        let r = decode_bytes(f);
        let fl = mbe::dstar::frame::Fields::from_bits(&r.speech);
        assert_eq!(fl.b0 as usize, i / 25, "フレーム {i}");
        assert_eq!(fl.b1, 15);
        assert_eq!(
            (fl.b2, fl.b3, fl.b4, fl.b5, fl.b6, fl.b7, fl.b8),
            (
                first.b2, first.b3, first.b4, first.b5, first.b6, first.b7, first.b8
            )
        );
    }
}
