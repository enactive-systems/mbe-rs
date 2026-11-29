//! スペクトル振幅の強調（BABA §8 式 105〜110、BABA-1 §6）と適応平滑（BABA §9 式 111〜116）。

use mbe::enhance::{Smoother, enhance};
use mbe::{MAX_L, MbeParams, ParamKind};

const TAU: f32 = 2.0 * std::f32::consts::PI;

/// 試験用の線形合同法（依存を増やさないため）。
struct Lcg(u64);
impl Lcg {
    fn next_u32(&mut self) -> u32 {
        self.0 = self
            .0
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        (self.0 >> 33) as u32
    }
    /// [0, 1)
    fn unit(&mut self) -> f32 {
        (self.next_u32() >> 8) as f32 / (1u32 << 24) as f32
    }
}

/// 乱択の音声フレーム。振幅は 2^(0..max_log2)、ときどき 0 を混ぜる。
/// L と ω0 は半速度の範囲（L = 9〜56、L·ω0 ≲ 0.93π）に合わせる。
fn random_frame(rng: &mut Lcg, max_log2: f32) -> MbeParams {
    let mut p = MbeParams::silence();
    p.kind = ParamKind::Voice;
    p.l = 9 + (rng.next_u32() as usize % (MAX_L - 9 + 1));
    p.w0 = 0.9275 * std::f32::consts::PI / p.l as f32;
    for l in 1..=p.l {
        p.voiced[l] = rng.next_u32() & 1 == 1;
        p.m[l] = if rng.next_u32() % 16 == 0 {
            0.0
        } else {
            (rng.unit() * max_log2).exp2()
        };
        p.log2_m[l] = p.m[l].max(1e-6).log2();
    }
    p
}

fn energy(p: &MbeParams) -> f64 {
    (1..=p.l).map(|l| (p.m[l] as f64).powi(2)).sum()
}

/// 式 107 の重み（試験側で独立に書いたもの、f64）。
fn weight(p: &MbeParams, l: usize) -> f64 {
    let w0 = p.w0 as f64;
    let (mut r0, mut r1) = (0.0f64, 0.0f64);
    for k in 1..=p.l {
        let m2 = (p.m[k] as f64).powi(2);
        r0 += m2;
        r1 += m2 * (w0 * k as f64).cos();
    }
    let num =
        0.96 * std::f64::consts::PI * (r0 * r0 + r1 * r1 - 2.0 * r0 * r1 * (w0 * l as f64).cos());
    let den = w0 * r0 * (r0 * r0 - r1 * r1);
    (p.m[l] as f64).sqrt() * (num / den).powf(0.25)
}

#[test]
fn enhancement_preserves_the_energy_measure() {
    // BABA §8 式 109・110: γ は強調前後の Σ M² の差を消す（R_M0 = 式 105 を保存する）。
    let mut rng = Lcg(1);
    for i in 0..1000 {
        let mut p = random_frame(&mut rng, 14.0);
        let before = energy(&p);
        let log2_before = p.log2_m;
        enhance(&mut p);
        let after = energy(&p);
        assert!(
            ((after - before) / before).abs() < 1e-3,
            "frame {i}: R_M0 {before} -> {after}"
        );
        // log2_m（Λ̃l、予測の記憶）は触らない
        assert_eq!(p.log2_m, log2_before);
        for l in 1..=p.l {
            assert!(p.m[l].is_finite() && p.m[l] >= 0.0);
        }
    }
}

#[test]
fn enhancement_weights_are_clamped() {
    // 式 108: 8l ≤ L の高調波は重みなし、それ以外は重みを [0.5, 1.2] に切る。その後に全体へ γ（式 110）。
    let mut rng = Lcg(2);
    for _ in 0..300 {
        let mut orig = random_frame(&mut rng, 12.0);
        if orig.m[1] == 0.0 {
            orig.m[1] = 1.0; // γ の基準にする l = 1 を非零に
        }
        let mut p = orig.clone();
        enhance(&mut p);
        // L ≥ 9 なので l = 1 は重みなし ⟹ 比が γ になる。0 の高調波は避けて基準を取る。
        let lref = (1..=orig.l)
            .find(|&l| 8 * l <= orig.l && orig.m[l] > 0.0)
            .expect("8l ≤ L に非零の高調波がある");
        let gamma = (p.m[lref] / orig.m[lref]) as f64;
        let want_gamma = (energy(&orig)
            / (1..=orig.l)
                .map(|l| {
                    let m = orig.m[l] as f64;
                    let w = if 8 * l <= orig.l || m == 0.0 {
                        1.0
                    } else {
                        weight(&orig, l).clamp(0.5, 1.2)
                    };
                    (w * m).powi(2)
                })
                .sum::<f64>())
        .sqrt();
        assert!(
            (gamma - want_gamma).abs() / want_gamma < 1e-4,
            "γ {gamma} vs {want_gamma}"
        );
        for l in 1..=orig.l {
            if orig.m[l] == 0.0 {
                assert_eq!(p.m[l], 0.0);
                continue;
            }
            let w = p.m[l] as f64 / orig.m[l] as f64 / gamma;
            if 8 * l <= orig.l {
                assert!((w - 1.0).abs() < 1e-4, "l={l}: 8l ≤ L なのに重み {w}");
            } else {
                assert!(
                    (0.5 - 1e-4..=1.2 + 1e-4).contains(&w),
                    "l={l}: 重み {w} が [0.5, 1.2] の外"
                );
                let want = weight(&orig, l).clamp(0.5, 1.2);
                assert!(
                    (w - want).abs() < 1e-3,
                    "l={l}: 重み {w} vs 式 107/108 {want}"
                );
            }
        }
    }
}

#[test]
fn enhancement_of_all_zero_amplitudes_is_finite() {
    let mut p = MbeParams::silence();
    p.kind = ParamKind::Voice;
    enhance(&mut p);
    for l in 1..=p.l {
        assert_eq!(p.m[l], 0.0);
    }
}

#[test]
fn smoothing_is_identity_without_errors() {
    // ε_R = 0・ε_T = 0: V_M = ∞（式 112）、τ_M = 20480（式 115）。
    // A_M = Σ M̄l < 20480 の範囲（振幅 ≤ 2^8、L ≤ 56 なら A_M ≤ 14336）では γ_M = 1（式 116）。
    let mut rng = Lcg(3);
    let mut s = Smoother::new();
    for _ in 0..100 {
        let mut p = random_frame(&mut rng, 8.0);
        enhance(&mut p);
        let want = p.clone();
        s.apply(&mut p, 0.0, 0);
        assert_eq!(p.m, want.m);
        assert_eq!(p.voiced, want.voiced);
        assert_eq!(s.amplitude_threshold(), 20480.0);
    }
}

#[test]
fn clean_loud_frame_is_limited_to_20480() {
    // 式 116 は誤りが無くても A_M ≥ τ_M(0) = 20480 なら振幅を縮める。
    let mut p = MbeParams::silence();
    p.kind = ParamKind::Voice;
    p.l = 20;
    for l in 1..=p.l {
        p.m[l] = 2048.0; // A_M = 40960
    }
    let mut s = Smoother::new();
    s.apply(&mut p, 0.0, 0);
    let a: f32 = (1..=p.l).map(|l| p.m[l]).sum();
    assert!((a - 20480.0).abs() < 0.5, "A_M = {a}");
}

#[test]
fn heavy_errors_force_voiced_and_limit_amplitude() {
    // BABA §9 式 112 は誤りが多いほど V_M を下げ、M̄l > V_M の高調波を有声にする（無声にする規定は無い）。
    // 式 115 は τ_M(0) = 6000 − 300 ε_T + τ_M(−1)、式 116 で A_M を τ_M(0) に抑える。
    let (e_r, e_t) = (0.05f32, 10u32);
    let mut p = MbeParams::silence();
    p.kind = ParamKind::Voice;
    p.l = 30;
    p.w0 = 0.9275 * std::f32::consts::PI / 30.0;
    for l in 1..=p.l {
        p.voiced[l] = false;
        p.m[l] = if l % 2 == 0 { 2000.0 } else { 10.0 };
    }
    let r_m0: f32 = (1..=p.l).map(|l| p.m[l] * p.m[l]).sum();
    let mut s = Smoother::new();
    s.apply(&mut p, e_r, e_t);

    // S_E(0) = 0.95·75000 + 0.05·R_M0（式 111、初期値 S_E = 75000 は BABA 付属書 A）
    let s_e = 0.95 * 75000.0 + 0.05 * r_m0;
    assert!((s.local_energy() - s_e).abs() / s_e < 1e-5);
    let v_m = 1.414 * s_e.powf(0.375);
    assert!(10.0 < v_m && v_m < 2000.0, "試験の前提 V_M = {v_m}");
    for l in 1..=p.l {
        assert_eq!(p.voiced[l], l % 2 == 0, "l={l}");
    }
    // τ_M(−1) の初期値は 20480（本実装の選択。規格の付属書 A に無い）
    let tau = 6000.0 - 300.0 * e_t as f32 + 20480.0;
    assert_eq!(s.amplitude_threshold(), tau);
    let a: f32 = (1..=p.l).map(|l| p.m[l]).sum();
    assert!((a - tau).abs() < 0.5, "A_M = {a}, τ_M = {tau}");
    // 振幅の比は保たれる（一律の γ_M）
    assert!((p.m[2] / p.m[1] - 200.0).abs() < 1e-2);
}

#[test]
fn vuv_threshold_middle_case() {
    // 式 112 の中段: ε_R ≤ 0.0125（ε_T > 4）なら V_M = 45.255·S_E^0.375 / exp(277.26 ε_R)。
    // 半速度には ε_4 が無いので ε_4 = 0 とみなす（本実装の読み）。
    let e_r = 0.01f32;
    let mut s = Smoother::new();
    let mut p = MbeParams::silence();
    p.kind = ParamKind::Voice;
    p.l = 10;
    let s_e = 0.95 * 75000.0f32; // R_M0 は後で足す
    let v_guess = 45.255 * s_e.powf(0.375) / (277.26 * e_r).exp();
    for l in 1..=p.l {
        // V_M の前後に振る
        p.m[l] = v_guess * if l <= 5 { 0.8 } else { 1.25 };
    }
    let r_m0: f32 = (1..=p.l).map(|l| p.m[l] * p.m[l]).sum();
    let s_e = 0.95 * 75000.0 + 0.05 * r_m0;
    let v_m = 45.255 * s_e.powf(0.375) / (277.26 * e_r).exp();
    let before = p.m;
    s.apply(&mut p, e_r, 5);
    for l in 1..=p.l {
        assert_eq!(
            p.voiced[l],
            before[l] > v_m,
            "l={l} M={} V_M={v_m}",
            before[l]
        );
    }
}

#[test]
fn vuv_threshold_with_nonzero_e4_uses_the_last_case() {
    // 式 112: ε_R ≤ 0.0125 でも ε_4 ≠ 0（全速度 IMBE）なら下段 V_M = 1.414·S_E^0.375。
    // ε_R = 0.01 では中段の V_M（45.255/e^2.77 ≈ 2.83·S_E^0.375）が下段（1.414·S_E^0.375）より大きい。
    // 2 つの間の振幅（中段の V_M の 0.8 倍）を置くと、ε_4 = 0 では無声のまま、ε_4 = 1 では有声になる。
    let e_r = 0.01f32;
    let mut p = MbeParams::silence();
    p.kind = ParamKind::Voice;
    p.l = 4;
    let v_mid = 45.255 * (0.95f32 * 75000.0).powf(0.375) / (277.26 * e_r).exp();
    for l in 1..=p.l {
        p.m[l] = v_mid * 0.8;
    }
    let r_m0: f32 = (1..=p.l).map(|l| p.m[l] * p.m[l]).sum();
    let s_e = 0.95 * 75000.0 + 0.05 * r_m0;
    let v_mid_now = 45.255 * s_e.powf(0.375) / (277.26 * e_r).exp();
    assert!(v_mid * 0.8 < v_mid_now && v_mid * 0.8 > 1.414 * s_e.powf(0.375));
    let mut a = p.clone();
    Smoother::new().apply_with_e4(&mut a, e_r, 5, 0);
    assert!((1..=a.l).all(|l| !a.voiced[l]), "ε_4 = 0 は中段");
    let mut b = p.clone();
    Smoother::new().apply_with_e4(&mut b, e_r, 5, 1);
    assert!((1..=b.l).all(|l| b.voiced[l]), "ε_4 = 1 は下段");
}

#[test]
fn smoothing_never_produces_nan() {
    // A_M = 0 や大きな ε_T（τ_M が負へ）でも有限・非負。
    let mut s = Smoother::new();
    let mut p = MbeParams::silence();
    p.kind = ParamKind::Voice;
    for _ in 0..200 {
        s.apply(&mut p, 0.2, 200);
        for l in 1..=p.l {
            assert!(p.m[l].is_finite() && p.m[l] >= 0.0);
        }
    }
    p.w0 = TAU / 32.0;
    for l in 1..=p.l {
        p.m[l] = 100.0;
    }
    s.apply(&mut p, 0.2, 200);
    for l in 1..=p.l {
        assert!(p.m[l].is_finite() && p.m[l] >= 0.0, "m[{l}] = {}", p.m[l]);
    }
}

#[test]
fn l_above_max_is_clamped() {
    // 公開の入口の防御: L > MAX_L（例 60）でも添字の範囲外で止まらず、MAX_L までを使う（`Synth` と同じ）。
    let mut rng = Lcg(7);
    let mut p = random_frame(&mut rng, 12.0);
    p.l = MAX_L;
    let mut q = p.clone();
    q.l = 60;
    enhance(&mut p);
    enhance(&mut q);
    assert_eq!(p.m, q.m, "L = 60 の強調は L = MAX_L と同じ");
    let (mut sp, mut sq) = (Smoother::new(), Smoother::new());
    sp.apply(&mut p, 0.01, 5);
    sq.apply(&mut q, 0.01, 5);
    assert_eq!(p.m, q.m, "L = 60 の平滑は L = MAX_L と同じ");
    assert_eq!(p.voiced, q.voiced);
    assert_eq!(sp.local_energy(), sq.local_energy());
    assert_eq!(q.l, 60, "L そのものは書き換えない");
}

#[test]
fn tau_m_carries_over_across_frames() {
    // 式 115: ε_R > .005 または ε_T > 6 のフレームでは τ_M(0) = 6000 − 300 ε_T + τ_M(−1)（前フレームの値を持ち越す）。
    // 誤りなし（ε_R ≤ .005 かつ ε_T ≤ 6）に戻ると 20480 へ戻る。
    let mut s = Smoother::new();
    let mut p = MbeParams::silence();
    p.kind = ParamKind::Voice;
    let mut tau = 20480.0f32; // 初期値（本実装の選択）
    for (e_r, e_t) in [
        (0.01, 5u32),
        (0.01, 5),
        (0.02, 12),
        (0.002, 7),
        (0.03, 17),
        (0.01, 0),
    ] {
        s.apply(&mut p, e_r, e_t);
        tau += 6000.0 - 300.0 * e_t as f32;
        assert_eq!(s.amplitude_threshold(), tau, "ε_R {e_r} ε_T {e_t}");
    }
    // 20480 + 4500 + 4500 + 2400 + 3900 + 900 + 6000
    assert_eq!(tau, 42680.0);
    s.apply(&mut p, 0.005, 6);
    assert_eq!(s.amplitude_threshold(), 20480.0, "誤りなしで 20480 へ戻る");
    // 半速度の ε_T の最大（軟判定 17）でも τ_M は減らない（6000 − 300·17 = 900 > 0）
    let before = s.amplitude_threshold();
    s.apply(&mut p, 0.05, 17);
    assert!(s.amplitude_threshold() > before);
}

#[test]
fn local_energy_has_floor_10000() {
    // 式 111: S_E(0) = max(0.95 S_E(−1) + 0.05 R_M0, 10000)。初期値 75000（付属書 A）から振幅 0 で減衰させると 10000 で止まる。
    let mut s = Smoother::new();
    let mut p = MbeParams::silence();
    p.kind = ParamKind::Voice;
    let mut expect = 75000.0f32;
    for _ in 0..100 {
        s.apply(&mut p, 0.0, 0);
        expect = (0.95 * expect).max(10000.0);
        assert!(
            (s.local_energy() - expect).abs() <= 1e-3 * expect,
            "S_E = {} 期待 {expect}",
            s.local_energy()
        );
    }
    assert_eq!(s.local_energy(), 10000.0, "下限 10000");
    // 下限から: R_M0 = 2·100² = 20000 なら 0.95·10000 + 0.05·20000 = 10500
    p.m[1] = 100.0;
    p.m[2] = 100.0;
    s.apply(&mut p, 0.0, 0);
    assert!(
        (s.local_energy() - 10500.0).abs() < 1e-2,
        "S_E = {}",
        s.local_energy()
    );
}
