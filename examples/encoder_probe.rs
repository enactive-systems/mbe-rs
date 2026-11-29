//! 分析器（`mbe::analysis`）の動作を合成した信号で見る（開発用）。
use mbe::analysis::Analyzer;

fn main() {
    let f0: f64 = std::env::args()
        .nth(1)
        .map(|s| s.parse().unwrap())
        .unwrap_or(120.0);
    let amp: f64 = std::env::args()
        .nth(2)
        .map(|s| s.parse().unwrap())
        .unwrap_or(1000.0);
    let noise: f64 = std::env::args()
        .nth(3)
        .map(|s| s.parse().unwrap())
        .unwrap_or(0.0);
    let mut an = Analyzer::new();
    let mut seed = 12345u64;
    let mut n = 0usize;
    for fr in 0..12 {
        let mut pcm = [0i16; 160];
        for x in pcm.iter_mut() {
            let t = n as f64 / 8000.0;
            let mut v = 0.0;
            let mut h = 1;
            while f0 > 0.0 && (h as f64) * f0 < 3800.0 {
                v += amp * (std::f64::consts::TAU * h as f64 * f0 * t).cos();
                h += 1;
            }
            seed = seed
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            let u = ((seed >> 11) as f64 / (1u64 << 53) as f64) * 2.0 - 1.0;
            v += noise * u * 1.732;
            *x = v.clamp(-32768.0, 32767.0) as i16;
            n += 1;
        }
        let a = an.push(&pcm);
        println!(
            "fr {fr}: PI {:.1} E {:.3} P {:.3} ({:.1}Hz) L {} K {} v {:?} m1..4 {:?} d {:?}",
            a.pitch_initial,
            a.e_initial,
            std::f32::consts::TAU / a.w0,
            a.w0 as f64 * 8000.0 / std::f64::consts::TAU,
            a.l,
            a.k,
            a.band_voiced[1..=a.k]
                .iter()
                .map(|&b| b as u8)
                .collect::<Vec<_>>(),
            &a.m[1..5],
            &a.d[1..=3.min(a.k)],
        );
    }
}
