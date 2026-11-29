//! 分析器（`mbe::analysis`、BABA §5）を合成した信号で確かめる。
//!
//! - 調波の和（各高調波の振幅 A、3.8kHz 未満）: ω̂0 が真の値の ±1/8 サンプル以内（精密化の刻み 1/4 サンプルの半分）、全帯が有声、
//!   M̂l ≈ A/2（式 43 は片側スペクトルの振幅）。
//! - 白色雑音（標準偏差 σ）: 大半の帯が無声、M̂l の平均 ≈ σ·√(Σ wR²)/Σ wR（式 44）。
//! - `#[ignore]`: 窓の式が付属書 B・C の表と一致する（`MBE_SPEC_DIR` に `scripts/mbe/setup-refs.sh` の抜いたテキスト）。
use mbe::analysis::{Analysis, Analyzer, window};

const TAU: f64 = std::f64::consts::TAU;

fn harmonic_frames(f0: f64, amp: f64, frames: usize) -> Vec<[i16; 160]> {
    let mut n = 0usize;
    (0..frames)
        .map(|_| {
            core::array::from_fn(|_| {
                let t = n as f64 / 8000.0;
                n += 1;
                let mut v = 0.0;
                let mut h = 1.0;
                while h * f0 < 3800.0 {
                    v += amp * (TAU * h * f0 * t).cos();
                    h += 1.0;
                }
                v.round().clamp(-32768.0, 32767.0) as i16
            })
        })
        .collect()
}

fn run(frames: &[[i16; 160]]) -> Vec<Analysis> {
    let mut an = Analyzer::new();
    frames.iter().map(|x| an.push(x)).collect()
}

#[test]
fn harmonic_signal_gives_its_pitch_voicing_and_amplitudes() {
    for f0 in [90.0, 120.0, 165.0, 210.0, 280.0] {
        let amp = 300.0;
        let out = run(&harmonic_frames(f0, amp, 12));
        // 最初の数フレームは入力の前の無音を含むので後半を見る
        for a in &out[6..] {
            let p = TAU / a.w0 as f64;
            let p_true = 8000.0 / f0;
            assert!(
                (p - p_true).abs() <= 0.125 + 1e-6,
                "f0 {f0}: P̂ {p} 対 {p_true}"
            );
            assert!(a.band_voiced[1..=a.k].iter().all(|&v| v), "f0 {f0}: {a:?}");
            // 3.8kHz 未満の高調波（最後の 2 本は窓の裾で欠ける）
            let top = ((3800.0 / f0) as usize).min(a.l).saturating_sub(2);
            for l in 1..=top {
                let r = a.m[l] as f64 / (amp / 2.0);
                // 測定（2026-11-21）: f0 = 90Hz は 0.948〜1.103（窓 221 点に周期が 2.5 個しか入らず隣の高調波が漏れる）、
                // 120Hz 以上は 0.999〜1.012
                let tol = if f0 < 100.0 { 0.12 } else { 0.03 };
                assert!((r - 1.0).abs() < tol, "f0 {f0}: M̂{l}/(A/2) = {r}");
            }
        }
    }
}

#[test]
fn white_noise_is_mostly_unvoiced_with_the_window_scaled_amplitude() {
    let sigma = 1000.0f64;
    let mut seed = 0x9e37_79b9_7f4a_7c15u64;
    let frames: Vec<[i16; 160]> = (0..40)
        .map(|_| {
            core::array::from_fn(|_| {
                seed ^= seed << 13;
                seed ^= seed >> 7;
                seed ^= seed << 17;
                let u = (seed >> 11) as f64 / (1u64 << 53) as f64;
                (sigma * 3f64.sqrt() * (2.0 * u - 1.0)).round() as i16
            })
        })
        .collect();
    let out = run(&frames);
    let wr = window::wr();
    let s1: f64 = wr.iter().map(|&v| v as f64).sum();
    let s2: f64 = wr.iter().map(|&v| (v as f64).powi(2)).sum();
    let expect = sigma * s2.sqrt() / s1;
    let (mut voiced, mut bands, mut msum, mut mn) = (0, 0, 0.0, 0);
    for a in &out[6..] {
        voiced += a.band_voiced[1..=a.k].iter().filter(|&&v| v).count();
        bands += a.k;
        for l in 1..=a.l {
            if !a.voiced[l] {
                msum += a.m[l] as f64;
                mn += 1;
            }
        }
    }
    let frac = voiced as f64 / bands as f64;
    let mean = msum / mn as f64;
    eprintln!("白色雑音: 有声の帯 {frac:.3}、無声の M̂ の平均 {mean:.1}（期待 {expect:.1}）");
    assert!(frac < 0.1, "{frac}");
    // |Sw|² の平均の平方根は振幅の平均より √(4/π) 大きい分布（レイリー）だが、帯の平均の平方根を取るので ±15% 以内
    assert!((mean / expect - 1.0).abs() < 0.15, "{mean} 対 {expect}");
}

/// 付属書 B・C の表（抜いたテキスト）と窓の式が全点で一致する。
#[test]
#[ignore]
fn windows_match_annex_b_and_c() {
    let dir = std::env::var("MBE_SPEC_DIR").expect("MBE_SPEC_DIR を設定する");
    let base = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).to_path_buf();
    let text = std::fs::read_to_string(base.join(&dir).join("baba_raw.txt")).expect("baba_raw.txt");
    let rows = |start: &str, end: &str| -> Vec<(i32, f64)> {
        let a = text.rfind(start).expect(start);
        let rest = &text[a..];
        let b = rest.find(end).unwrap_or(rest.len());
        rest[..b]
            .lines()
            .filter_map(|l| {
                let l = l.replace('\u{2212}', "-");
                let t: Vec<&str> = l.split_whitespace().collect();
                if t.len() != 2 || !t[1].contains('.') {
                    return None;
                }
                Some((t[0].parse().ok()?, t[1].parse().ok()?))
            })
            .collect()
    };
    let b = rows("Annex B Initial Pitch", "Annex C");
    assert_eq!(b.len(), 301);
    let wi = window::wi();
    for (n, v) in b {
        let d = (wi[(n + 150) as usize] as f64 - v).abs();
        assert!(
            d < 1e-7,
            "付属書 B n={n}: {} 対 {v}",
            wi[(n + 150) as usize]
        );
    }
    let c = rows("Annex C Pitch Re", "Annex D");
    assert_eq!(c.len(), 221);
    let wr = window::wr();
    for (n, v) in c {
        let d = (wr[(n + 110) as usize] as f64 - v).abs();
        assert!(
            d < 1e-6,
            "付属書 C n={n}: {} 対 {v}",
            wr[(n + 110) as usize]
        );
    }
    // 付属書 D（n = −1 の行は抜いたテキストで負号が落ちるので、n ≥ 0 の行だけ比べる）
    let d = rows("Annex D FIR", "Annex E");
    for (n, v) in d.into_iter().filter(|&(n, _)| n >= 0) {
        assert!(
            (window::HLPF[n as usize] as f64 - v).abs() < 1e-9,
            "付属書 D n={n}"
        );
    }
}
