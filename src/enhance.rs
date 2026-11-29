//! スペクトル振幅の強調と適応平滑（BABA §8–9、BABA-1 §6）。
//!
//! 半速度（BABA-1）は §6 で「強調は BABA 第 8 章の手順による」とだけ定め、定数を変えていない。
//! 適応平滑（BABA 第 9 章）も BABA-1 は §5 の前置きで「使う」と述べるだけで、半速度用の定数は無い。
//! ⟹ 式と定数はすべて BABA のまま。誤り率 ε_R・ε_T は BABA-1 §5.5（式 55・56）で呼び出し側が計算して渡す。

use crate::types::MbeParams;

/// スペクトル振幅の強調（BABA §8 式 105〜110）。
///
/// 入力は `p.m`（BABA-1 式 46 の M̃l、強調の前）で、強調の後の M̄l で上書きする。
/// `p.log2_m`（Λ̃l、予測の記憶）は触らない（BABA §8:「強調前の振幅は後のフレームの予測に要る」）。
///
/// 式 107 の重みは振幅の一律の倍率に依らない（R が s² 倍なら括弧の中は s⁻² 倍、√M̃l は s^½ 倍）ので、
/// 最大の振幅で割った値で計算して桁あふれを避ける。式 109 の γ も同じ。
///
/// `p.l` が `MAX_L` を超えるときは `MAX_L` までを使う（`Synth::synthesize` と同じ。添字の範囲外で止まらない）。
// 式の添字 l（1..=L）のまま書くため、添字のループの lint は外す
#[allow(clippy::needless_range_loop)]
pub fn enhance(p: &mut MbeParams) {
    let l_max = p.l.min(crate::types::MAX_L);
    let peak = (1..=l_max).map(|l| p.m[l]).fold(0.0f32, f32::max);
    if !peak.is_finite() || peak <= 0.0 {
        // 全部 0（または不正値）なら強調するものが無い（式 109 の分母が 0 になる）
        return;
    }
    let mut u = [0.0f32; crate::types::MAX_L + 1];
    for l in 1..=l_max {
        u[l] = p.m[l] / peak;
    }

    // 式 105・106
    let (mut r0, mut r1) = (0.0f32, 0.0f32);
    for l in 1..=l_max {
        let m2 = u[l] * u[l];
        r0 += m2;
        r1 += m2 * (p.w0 * l as f32).cos();
    }

    // 式 107・108
    let den = p.w0 * r0 * (r0 * r0 - r1 * r1);
    let mut e = [0.0f32; crate::types::MAX_L + 1];
    for l in 1..=l_max {
        e[l] = if 8 * l <= l_max || u[l] == 0.0 {
            // 8l ≤ L は重みなし。振幅 0 は重みを掛けても 0（式 107 の √M̃l = 0）
            u[l]
        } else {
            let num = 0.96
                * std::f32::consts::PI
                * (r0 * r0 + r1 * r1 - 2.0 * r0 * r1 * (p.w0 * l as f32).cos());
            let w = u[l].sqrt() * (num / den).powf(0.25);
            if !w.is_finite() {
                // 分母 R_M0² − R_M1² が 0 に潰れたとき（規格の想定外）は強調しない
                u[l]
            } else if w > 1.2 {
                1.2 * u[l]
            } else if w < 0.5 {
                0.5 * u[l]
            } else {
                w * u[l]
            }
        };
    }

    // 式 109・110: Σ M̄l² を R_M0 に戻す
    let sum: f32 = (1..=l_max).map(|l| e[l] * e[l]).sum();
    let gamma = (r0 / sum).sqrt();
    for l in 1..=l_max {
        p.m[l] = gamma * e[l] * peak;
    }
}

/// 適応平滑の状態（BABA §8 式 111 の S_E と §9 式 115 の τ_M）。
#[derive(Clone, Debug)]
pub struct Smoother {
    /// 局所エネルギー S_E（式 111）。初期値 75000（BABA 付属書 A）。
    s_e: f32,
    /// 振幅のしきい値 τ_M（式 115）。初期値は規格に無いので 20480（誤りが無いときの値）を置く。
    tau_m: f32,
}

impl Default for Smoother {
    fn default() -> Self {
        Self::new()
    }
}

impl Smoother {
    pub fn new() -> Self {
        Self {
            s_e: 75000.0,
            tau_m: 20480.0,
        }
    }

    /// 直近の `apply` で更新した S_E（式 111）。
    pub fn local_energy(&self) -> f32 {
        self.s_e
    }

    /// 直近の `apply` で更新した τ_M（式 115）。
    pub fn amplitude_threshold(&self) -> f32 {
        self.tau_m
    }

    /// 適応平滑（BABA §9 式 112〜116。S_E の更新＝§8 式 111 もここで行う）。
    ///
    /// `p.m` は `enhance` の後の M̄l。`e_r` = ε_R(0)、`e_t` = ε_T（BABA-1 §5.5 式 55・56）。
    /// フレームの反復・消音の経路では呼ばない（BABA Flow Chart 9: 平滑は (c) の経路だけ）。
    ///
    /// 式 111 の R_M0 は強調前の Σ M̃l² だが、強調は式 109・110 でこれを保存するので Σ M̄l² から計算する。
    ///
    /// 半速度での読み:
    /// - 式 112 中段の条件「ε_4 = 0」: 半速度の符号は c̃0・c̃1 の 2 本だけで ε_4 に当たるものが無い。ε_4 = 0 とみなす。
    /// - 式 115・116: τ_M(0) が減るのは ε_T > 20 のときだけ（6000 − 300 ε_T < 0）。半速度の ε_T は硬判定で ≤ 7
    ///   （ε0 ≤ 4・ε1 ≤ 3）、軟判定（Chase、`fec::golay`）でも ≤ 17（c0 は反転 5 + 訂正 3 + パリティ 1 = 9、c1 は 5 + 3 = 8）
    ///   ⟹ 6000 − 300 ε_T ≥ 900 > 0 で、**半速度では τ_M は減らない**（τ_M ≤ 0 は起きない）。
    ///   τ_M ≤ 0 では式 116 の γ_M が負になるので、ε_T の大きい全速度や直接の呼び出しに備えて γ_M を 0 で下から切る。
    ///   A_M = 0 では γ_M = 1。
    ///
    /// `p.l` が `MAX_L` を超えるときは `MAX_L` までを使う（`enhance`・`Synth::synthesize` と同じ）。
    pub fn apply(&mut self, p: &mut MbeParams, e_r: f32, e_t: u32) {
        self.apply_with_e4(p, e_r, e_t, 0);
    }

    /// `apply` に、式 112 中段の条件「ε_4 = 0」の ε_4 を渡す版（全速度 IMBE 用。ε_4 = û4 の Hamming(15,11) が訂正したビット数、BABA §7.6）。
    /// `e4 == 0` なら `apply` と同じ。
    pub fn apply_with_e4(&mut self, p: &mut MbeParams, e_r: f32, e_t: u32, e4: u32) {
        let l_max = p.l.min(crate::types::MAX_L);
        let e_t_f = e_t as f32;

        // 式 111
        let r_m0: f32 = (1..=l_max).map(|l| p.m[l] * p.m[l]).sum();
        let s = 0.95 * self.s_e + 0.05 * r_m0;
        self.s_e = if s >= 10000.0 { s } else { 10000.0 };

        // 式 112
        let v_m = if e_r <= 0.005 && e_t <= 4 {
            f32::INFINITY
        } else if e_r <= 0.0125 && e4 == 0 {
            45.255 * self.s_e.powf(0.375) / (277.26 * e_r).exp()
        } else {
            1.414 * self.s_e.powf(0.375)
        };

        // 式 113
        for l in 1..=l_max {
            if p.m[l] > v_m {
                p.voiced[l] = true;
            }
        }

        // 式 114
        let a_m: f32 = (1..=l_max).map(|l| p.m[l]).sum();
        // 式 115
        self.tau_m = if e_r <= 0.005 && e_t <= 6 {
            20480.0
        } else {
            6000.0 - 300.0 * e_t_f + self.tau_m
        };
        // 式 116
        let gamma_m = if self.tau_m > a_m || a_m <= 0.0 {
            1.0
        } else {
            (self.tau_m / a_m).max(0.0)
        };
        if gamma_m != 1.0 {
            for l in 1..=l_max {
                p.m[l] *= gamma_m;
            }
        }
    }
}
