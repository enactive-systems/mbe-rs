//! 全速度の比較用の試験フレームを欄の値から組み立てる（音声に似た構造を持たせた簡単な詰め込み。符号器ではない）。
//!
//! 区間（10〜40 フレーム）ごとに「有声」「無声」「小声」を選び、その中で:
//! - b0（ピッチ）は 30..=170 の酔歩（±2）。
//! - b1（帯ごとの有声/無声）は有声区間で下の帯ほど有声（上位 K/2〜K 帯）、無声区間で全帯無声、小声区間は有声区間と同じ。
//! - b2（G̃1、付属書 E の添字）は区間の目標（有声 38〜50、無声 24〜34、小声 6〜14）へ ±2 で寄せる。
//! - b3（G̃2 = スペクトルの傾き）は有声で G̃2 ≈ +0.3〜0.7（低域が強い）、無声で −0.2〜+0.1 を量子化した値。b4..b7 は中央 ±1。
//! - b8..b_{L+1}（高次の DCT 係数）は中央 ±1。b_{L+2}（同期）は 0, 1 を交互に（§6.5）。
//!   予測（式 77、ρ = 0.4〜0.7）を通るので、残差の形はフレームをまたいで 1/(1 − ρ) 倍まで積み上がる。
#![allow(dead_code)]

use mbe::imbe::VoiceFields;
use mbe::imbe::frame::{field_widths, fields_from, l_from_b0, pack};
use mbe::tables::imbe::{GAIN_BITS, GAIN_STEP};

pub struct Rng(pub u64);
impl Rng {
    pub fn next(&mut self) -> u64 {
        self.0 ^= self.0 >> 12;
        self.0 ^= self.0 << 25;
        self.0 ^= self.0 >> 27;
        self.0.wrapping_mul(0x2545_f491_4f6c_dd1d)
    }
    pub fn range(&mut self, lo: i32, hi: i32) -> i32 {
        lo + (self.next() % (hi - lo + 1) as u64) as i32
    }
    pub fn unit(&mut self) -> f32 {
        (self.next() >> 40) as f32 / (1u64 << 24) as f32
    }
}

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Segment {
    Voiced,
    Unvoiced,
    Quiet,
}

/// `n` フレームの欄と û0..û7。
pub fn speech_like(n: usize, seed: u64) -> Vec<(VoiceFields, [u16; 8], Segment)> {
    let mut r = Rng(seed);
    let mut out = Vec::with_capacity(n);
    let (mut b0, mut b2) = (90i32, 30i32);
    let mut seg = Segment::Voiced;
    let mut left = 0;
    let (mut target, mut tilt) = (44i32, 0.5f32);
    let mut sync = 0u16;
    for _ in 0..n {
        if left == 0 {
            seg = match r.next() % 3 {
                0 => Segment::Voiced,
                1 => Segment::Unvoiced,
                _ => Segment::Quiet,
            };
            left = r.range(10, 40);
            target = match seg {
                Segment::Voiced => r.range(38, 50),
                Segment::Unvoiced => r.range(24, 34),
                Segment::Quiet => r.range(6, 14),
            };
            tilt = match seg {
                Segment::Unvoiced => -0.2 + 0.3 * r.unit(),
                _ => 0.3 + 0.4 * r.unit(),
            };
        }
        left -= 1;
        b0 = (b0 + r.range(-2, 2)).clamp(30, 170);
        b2 = (b2 + (target - b2).clamp(-2, 2) + r.range(-1, 1)).clamp(0, 63);
        let l = l_from_b0(b0 as u8);
        let w = field_widths(l);
        let k = w[1] as u32;
        let mut rest = vec![0u16; 60];
        rest[1] = match seg {
            Segment::Unvoiced => 0,
            _ => {
                let nv = r.range((k / 2) as i32, k as i32) as u32;
                (((1u32 << nv) - 1) << (k - nv)) as u16
            }
        };
        rest[2] = b2 as u16;
        let row = l - 9;
        for m in 3..=7 {
            let bits = GAIN_BITS[row][m - 3];
            let center = 1i32 << (bits - 1);
            let v = if m == 3 {
                let step = GAIN_STEP[row][0];
                (tilt / step - 0.5).round() as i32 + center
            } else {
                center + r.range(-1, 1)
            };
            rest[m] = v.clamp(0, (1 << bits) - 1) as u16;
        }
        for m in 8..=l + 1 {
            if w[m] > 0 {
                let center = 1i32 << (w[m] - 1);
                rest[m] = (center + r.range(-1, 0)).clamp(0, (1 << w[m]) - 1) as u16;
            }
        }
        rest[l + 2] = sync;
        sync ^= 1;
        let f = fields_from(b0 as u8, &rest);
        out.push((f, pack(&f), seg));
    }
    out
}
