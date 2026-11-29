//! 分析の窓と前処理のフィルタ（BABA 付属書 B・C・D、§5 式 3）。
//!
//! # 出自
//! - 付属書 B（初期ピッチ推定の窓 wI(n)、n = −150..=150、Σ wI² = 1）と付属書 C（ピッチ精密化の窓 wR(n)、n = −110..=110）は
//!   **表を写さず、表を再現する式で計算する**。手元の PDF から抜いたテキストの表に当てはめると、
//!   wR(n) = I0(6·√(1 − (n/110)²)) / I0(6)（Kaiser 窓、β = 6.0）が全 221 点で最大誤差 6.6e-7（表の 6 桁の丸め）、
//!   wI(n) = c·I0(5.25·√(1 − (n/150)²))（Kaiser 窓、β = 5.25、c は Σ wI² = 1 にする定数、式 6）が全 301 点で最大誤差 3.4e-8 で一致した。
//!   試験 `tests/encoder_analysis.rs` の `#[ignore]` 試験が抜いたテキストと全点を比べる（`MBE_SPEC_DIR`）。
//! - 付属書 D（21 点の低域通過 FIR hLPF(n)、n = −10..=10）は閉じた式が見つからなかったので（窓関数法の当てはめで最大誤差 5.6e-4）、
//!   規格の 11 個の値（対称なので n = 0..=10）を転記する。抜いたテキストでは n = −1 の行の負号が落ちている（「1 .278990」）が、
//!   対称な係数列なので n = ±1 とも .278990 と読む。
//! - 高域通過フィルタ H(z) = (1 − z⁻¹)/(1 − .99 z⁻¹)（§5 式 3）。

/// 初期ピッチ推定の窓の半幅（付属書 B: n = −150..=150）。
pub const WI_HALF: usize = 150;
/// ピッチ精密化の窓の半幅（付属書 C: n = −110..=110）。
pub const WR_HALF: usize = 110;
/// 低域通過 FIR の半幅（付属書 D: n = −10..=10）。
pub const LPF_HALF: usize = 10;

/// 付属書 D の hLPF(n)、n = 0..=10（hLPF(−n) = hLPF(n)）。
pub const HLPF: [f32; LPF_HALF + 1] = [
    0.351338, 0.278990, 0.118754, -0.015116, -0.055990, -0.026955, 0.008800, 0.016601, 0.005666,
    -0.002831, -0.002898,
];

/// 第 1 種変形ベッセル関数 I0（級数）。
fn bessel_i0(x: f64) -> f64 {
    let mut sum = 1.0;
    let mut term = 1.0;
    let h = x / 2.0;
    for k in 1..60 {
        term *= (h / k as f64) * (h / k as f64);
        sum += term;
        if term < 1e-17 * sum {
            break;
        }
    }
    sum
}

/// Kaiser 窓 I0(β√(1 − (n/half)²)) / I0(β)、n = −half..=half を添字 n + half に。
fn kaiser(beta: f64, half: usize) -> Vec<f64> {
    let d = bessel_i0(beta);
    (0..=2 * half)
        .map(|i| {
            let x = (i as f64 - half as f64) / half as f64;
            bessel_i0(beta * (1.0 - x * x).max(0.0).sqrt()) / d
        })
        .collect()
}

/// 付属書 C の wR(n)、添字 n + 110（Kaiser、β = 6.0、半幅 110）。
pub fn wr() -> Vec<f32> {
    kaiser(6.0, WR_HALF).into_iter().map(|v| v as f32).collect()
}

/// 付属書 B の wI(n)、添字 n + 150（Kaiser、β = 5.25、半幅 150、Σ wI² = 1 に正規化。式 6）。
pub fn wi() -> Vec<f32> {
    let w = kaiser(5.25, WI_HALF);
    let s = w.iter().map(|v| v * v).sum::<f64>().sqrt();
    w.into_iter().map(|v| (v / s) as f32).collect()
}

/// §5 式 3 の高域通過フィルタ H(z) = (1 − z⁻¹)/(1 − .99 z⁻¹)。
#[derive(Clone, Debug, Default)]
pub struct HighPass {
    x1: f32,
    y1: f32,
}

impl HighPass {
    pub fn new() -> Self {
        Self::default()
    }

    /// 1 サンプルを通す。
    pub fn step(&mut self, x: f32) -> f32 {
        let y = x - self.x1 + 0.99 * self.y1;
        self.x1 = x;
        self.y1 = y;
        y
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn windows_have_the_annex_sums() {
        // 付属書 C の Σ wR = 110.019872・Σ wR² = 80.683623（synth.rs の定数と同じ値）
        let r = wr();
        let s: f64 = r.iter().map(|&v| v as f64).sum();
        let s2: f64 = r.iter().map(|&v| (v as f64).powi(2)).sum();
        assert!((s - 110.019872).abs() < 1e-4, "{s}");
        assert!((s2 - 80.683623).abs() < 1e-4, "{s2}");
        let i = wi();
        let e: f64 = i.iter().map(|&v| (v as f64).powi(2)).sum();
        assert!((e - 1.0).abs() < 1e-6);
        // 付属書 B の端と中央
        assert!((i[0] - 0.00270174).abs() < 1e-7, "{}", i[0]);
        assert!((i[150] - 0.09207659).abs() < 1e-7, "{}", i[150]);
        // 付属書 D の和はほぼ 1
        let d: f32 = HLPF[0] + 2.0 * HLPF[1..].iter().sum::<f32>();
        assert!((d - 1.00138).abs() < 1e-5, "{d}");
    }
}
