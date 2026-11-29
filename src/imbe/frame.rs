//! 全速度の欄の並べ替え（BABA §7.1、印刷 38〜40 ページ、図 22〜24）と L̃・K̃ の決め方（§6.1 式 46〜48）。
//!
//! # 出自
//! - b0..b_{L+2} の幅: b0 は 8（§6.1、表 2）、b1 は K̃（§6.2 式 49）、b2 は 6（§6.3.1、付属書 E）、b3..b7 は付属書 F の B̃m、
//!   b8..b_{L+1} は付属書 G、b_{L+2} は 1（§6.5）。合計は全 L で 88（生成スクリプトと試験で確かめた）。
//! - 並べ替え（§7.1 本文）: û0 のビット 11..6 = b0 のビット 7..2、û0 のビット 5..3 = b2 のビット 5..3、
//!   続いて b3..b_{L+1} を図 22 の順（ビット番号の大きい行から小さい行へ、各行は b3 から b_{L+1} へ。各欄は LSB を行 0 に揃える）に
//!   走査したビットで û0 のビット 2..0、û1..û3 を埋める（ここまで 48 ビット）。û4 のビット 10 から、b1 の全ビット（MSB から）、
//!   b2 のビット 2・1、走査の続きで û7 のビット 4 まで埋め、û7 のビット 3..0 = b2 のビット 0、b0 のビット 1、b0 のビット 0、b_{L+2}。
//!   図 22 の「ビット 10 の行から」は、欄の最大幅が 10（付属書 F の L = 9 の b3）なので実際にはビット 9 の行から始まる。
//! - §10 の符号化例（L = 16、表 8〜10）と、mbelib の bo 表（全 48 個の L）と一致することを試験と生成スクリプトで確かめた。
//!
//! # L̃ の求め方
//! 式 46・47: ω̃0 = 4π/(b̃0 + 39.5)、L̃ = ⌊.9254 ⌊π/ω̃0 + .25⌋⌋。π/ω̃0 + .25 = (b̃0 + 40.5)/4 は b̃0 が整数なら整数にならないので、
//! 浮動小数点の誤差で床が動くことは無い（整数の割り算で計算する）。b̃0 = 0..=207 で L̃ = 9..=56。

use super::{ImbeFrame, L_MAX, L_MIN, MAX_FIELDS, MAX_VOICE_B0, U_WIDTHS, VoiceFields};
use crate::tables::imbe::{GAIN_BITS, HOC_BITS};

/// 式 46・47 の L̃（b0 ≤ 207 のとき）。
pub fn l_from_b0(b0: u8) -> usize {
    // ⌊π/ω̃0 + .25⌋ = ⌊(b̃0 + 40.5)/4⌋ = ⌊(2 b̃0 + 81)/8⌋
    let n = (2 * b0 as u32 + 81) / 8;
    // ⌊.9254 n⌋ = ⌊9254 n / 10000⌋
    (9254 * n / 10000) as usize
}

/// 式 46 の ω̃0 [rad/サンプル]。
pub fn w0_from_b0(b0: u8) -> f32 {
    4.0 * core::f32::consts::PI / (b0 as f32 + 39.5)
}

/// 式 48 の K̃。
#[allow(clippy::manual_div_ceil)] // 規格の書き方 ⌊(L̃+2)/3⌋ のまま
pub fn k_from_l(l: usize) -> usize {
    if l <= 36 { (l + 2) / 3 } else { 12 }
}

/// b0..b_{L+2} のビット幅（添字 L+3 以降は 0）。
pub fn field_widths(l: usize) -> [u8; MAX_FIELDS] {
    assert!((L_MIN..=L_MAX).contains(&l), "L = {l}");
    let mut w = [0u8; MAX_FIELDS];
    w[0] = 8;
    w[1] = k_from_l(l) as u8;
    w[2] = 6;
    w[3..8].copy_from_slice(&GAIN_BITS[l - L_MIN]);
    w[8..l + 2].copy_from_slice(&HOC_BITS[l - L_MIN][..l - 6]);
    w[l + 2] = 1;
    w
}

/// §7.1 の並べ替え: û0 の MSB から û7 の LSB まで（88 ビット）の各ビットが (b の番号, b のビット番号) のどれか。
pub fn priority_order(l: usize) -> [(u8, u8); 88] {
    let w = field_widths(l);
    // 図 22 の走査
    let mut scan = [(0u8, 0u8); 88];
    let mut ns = 0;
    for row in (0..10u8).rev() {
        for (m, &wm) in w.iter().enumerate().take(l + 2).skip(3) {
            if wm > row {
                scan[ns] = (m as u8, row);
                ns += 1;
            }
        }
    }
    let k = w[1];
    debug_assert_eq!(ns, 73 - k as usize);
    let mut order = [(0u8, 0u8); 88];
    let mut n = 0;
    let mut push = |o: &mut [(u8, u8); 88], v: (u8, u8)| {
        o[n] = v;
        n += 1;
    };
    for bit in (2..8).rev() {
        push(&mut order, (0, bit));
    }
    for bit in (3..6).rev() {
        push(&mut order, (2, bit));
    }
    for &s in &scan[..39] {
        push(&mut order, s);
    }
    for bit in (0..k).rev() {
        push(&mut order, (1, bit));
    }
    push(&mut order, (2, 2));
    push(&mut order, (2, 1));
    for &s in &scan[39..ns] {
        push(&mut order, s);
    }
    push(&mut order, (2, 0));
    push(&mut order, (0, 1));
    push(&mut order, (0, 0));
    push(&mut order, ((l + 2) as u8, 0));
    debug_assert_eq!(n, 88);
    order
}

/// 88 ビットの並びの位置 p（û0 の MSB = 0）が (û の番号, û のビット番号) のどれか。
fn u_position(p: usize) -> (usize, u8) {
    let mut p = p;
    for (i, &w) in U_WIDTHS.iter().enumerate() {
        if p < w as usize {
            return (i, w - 1 - p as u8);
        }
        p -= w as usize;
    }
    unreachable!("88 ビットを超えた")
}

/// û0..û7 から b0 を取り出す（û0 のビット 11..6 と û7 のビット 2..1）。
pub fn b0_of(info: &[u16; 8]) -> u8 {
    ((((info[0] >> 6) & 0x3f) << 2) | ((info[7] >> 1) & 3)) as u8
}

/// û0..û7 → フレーム（§7.1 の逆、§6.1）。
pub fn unpack(info: [u16; 8]) -> ImbeFrame {
    let b0 = b0_of(&info);
    if b0 > MAX_VOICE_B0 {
        return ImbeFrame::Invalid { b0 };
    }
    let l = l_from_b0(b0);
    let mut b = [0u16; MAX_FIELDS];
    for (p, &(m, bit)) in priority_order(l).iter().enumerate() {
        let (i, ub) = u_position(p);
        b[m as usize] |= ((info[i] >> ub) & 1) << bit;
    }
    ImbeFrame::Voice(VoiceFields { l: l as u8, b })
}

/// 欄 → û0..û7。`f.l` は b0 から決まる値と同じでなければならない（違えば b0 の L を使い、debug では止める）。
/// 各欄は幅を超えるビットを捨てる。b0 > 207 は呼び出し側の誤りで、debug では止め、release では 207 に丸める。
pub fn pack(f: &VoiceFields) -> [u16; 8] {
    debug_assert!(f.b[0] <= MAX_VOICE_B0 as u16, "b0 = {}", f.b[0]);
    let b0 = (f.b[0].min(MAX_VOICE_B0 as u16)) as u8;
    let l = l_from_b0(b0);
    debug_assert_eq!(l, f.l as usize, "b0 の L と欄の L が違う");
    let mut b = f.b;
    b[0] = b0 as u16;
    let mut info = [0u16; 8];
    for (p, &(m, bit)) in priority_order(l).iter().enumerate() {
        let (i, ub) = u_position(p);
        info[i] |= ((b[m as usize] >> bit) & 1) << ub;
    }
    info
}

/// b0 と残りの欄の値から [`VoiceFields`] を作る（試験・解析用の簡単な詰め込み）。`rest[m]` が b_m（m ≥ 1）。
/// 各欄は幅でマスクし、b0 は 207 に丸める。
pub fn fields_from(b0: u8, rest: &[u16]) -> VoiceFields {
    let b0 = b0.min(MAX_VOICE_B0);
    let l = l_from_b0(b0);
    let w = field_widths(l);
    let mut b = [0u16; MAX_FIELDS];
    b[0] = b0 as u16;
    for m in 1..l + 3 {
        let v = rest.get(m).copied().unwrap_or(0);
        b[m] = v & ((1u32 << w[m]) - 1) as u16;
    }
    VoiceFields { l: l as u8, b }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn widths_sum_to_88_for_every_l() {
        for l in L_MIN..=L_MAX {
            let w = field_widths(l);
            assert_eq!(w.iter().map(|&x| x as u32).sum::<u32>(), 88, "L = {l}");
            assert!(w.iter().all(|&x| x <= 12));
        }
    }

    #[test]
    fn l_covers_9_to_56() {
        assert_eq!(l_from_b0(0), 9);
        assert_eq!(l_from_b0(207), 56);
        let mut prev = 9;
        for b0 in 0..=207u8 {
            let l = l_from_b0(b0);
            assert!(l == prev || l == prev + 1);
            prev = l;
            // 浮動小数点の式 47 と同じ
            let f = (0.9254f64
                * ((core::f64::consts::PI / (4.0 * core::f64::consts::PI / (b0 as f64 + 39.5)))
                    + 0.25)
                    .floor())
            .floor() as usize;
            assert_eq!(l, f, "b0 = {b0}");
        }
    }

    /// 並べ替えは 88 ビットの全単射。
    #[test]
    fn priority_order_is_a_bijection() {
        for l in L_MIN..=L_MAX {
            let w = field_widths(l);
            let mut seen = [[false; 12]; MAX_FIELDS];
            for &(m, bit) in priority_order(l).iter() {
                assert!(bit < w[m as usize]);
                assert!(!seen[m as usize][bit as usize]);
                seen[m as usize][bit as usize] = true;
            }
        }
    }
}
