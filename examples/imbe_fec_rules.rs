//! 全速度の誤り訂正と §7.7 の繰り返しの規則（式 97・98）・§7.8 の消音（ε_R > .0875）を、合成の BPSK で比べる測定。
//!
//! 使い方: `cargo run --release -p mbe --example imbe_fec_rules`
//!
//! 乱数の û0..û7 を符号化し（`fec::encode_frame`）、BPSK・AWGN（Eb/N0 は情報 88 ビットあたり）を通して、硬判定 `fec::decode_frame` と
//! 軟判定 `fec::decode_frame_soft`（Golay は Chase-II、Hamming は最尤）で復号する。「正しい」は û0..û3（Golay で守る上位 48 ビット）が
//! 送ったものと一致すること。規則ごとに、連続したフレームの列として ε_R（式 96）を回しながら、
//! 通常（正）・通常（誤）・繰り返し・ε_R の消音 を数える（`decoder::Decoder` と同じ判定。連続の無効による消音は数えない）。

use mbe::imbe::decoder::RepeatRule;
use mbe::imbe::{FRAME_BITS, FecResult, U_WIDTHS, fec};

struct Rng(u64);
impl Rng {
    fn next(&mut self) -> u64 {
        self.0 ^= self.0 >> 12;
        self.0 ^= self.0 << 25;
        self.0 ^= self.0 >> 27;
        self.0.wrapping_mul(0x2545_f491_4f6c_dd1d)
    }
    fn unit(&mut self) -> f32 {
        ((self.next() >> 40) as f32 + 0.5) / (1u64 << 24) as f32
    }
    fn gauss(&mut self) -> f32 {
        let (u1, u2) = (self.unit(), self.unit());
        (-2.0 * u1.ln()).sqrt() * (2.0 * std::f32::consts::PI * u2).cos()
    }
}

fn tally(stream: &[(FecResult, bool)], rule: RepeatRule) -> [u32; 4] {
    let mut e_r = 0.0f32;
    let mut t = [0u32; 4];
    for (f, ok) in stream {
        let e_t = f.error_total();
        e_r = 0.95 * e_r + 0.000365 * e_t as f32;
        if e_r > 0.0875 {
            t[3] += 1;
        } else if rule.rejects(f.errors[0], e_t, e_r) {
            t[2] += 1;
        } else if *ok {
            t[0] += 1;
        } else {
            t[1] += 1;
        }
    }
    t
}

fn main() {
    let n = 20000;
    let rules: Vec<(String, RepeatRule)> = {
        let mut v = vec![(
            "規格（ε0≥2 かつ εT≥10+40εR）".to_string(),
            RepeatRule::STANDARD,
        )];
        for e0 in [2u8, 3, 4] {
            for base in [12.0f32, 14.0, 16.0, 18.0] {
                v.push((
                    format!("ε0≥{e0} かつ εT≥{base}+40εR"),
                    RepeatRule {
                        e0,
                        et_base: base,
                        et_slope: 40.0,
                    },
                ));
            }
        }
        v
    };
    for ebn0_db in [2.0f32, 3.0, 4.0, 5.0, 6.0] {
        let es_n0 = 10f32.powf(ebn0_db / 10.0) * 88.0 / 144.0;
        let sigma = (1.0 / (2.0 * es_n0)).sqrt();
        let mut r = Rng(0xfec0 + ebn0_db as u64);
        let (mut hard, mut soft) = (Vec::with_capacity(n), Vec::with_capacity(n));
        let (mut e_hist_h, mut e_hist_s) = (0f64, 0f64);
        for _ in 0..n {
            let info: [u16; 8] =
                core::array::from_fn(|i| (r.next() as u16) & ((1 << U_WIDTHS[i]) - 1));
            let bits = fec::encode_frame(info);
            let rx: [f32; FRAME_BITS] = core::array::from_fn(|t| {
                (if bits[t] == 1 { 1.0 } else { -1.0 }) + sigma * r.gauss()
            });
            let llr: [f32; FRAME_BITS] = core::array::from_fn(|t| 2.0 * rx[t] / (sigma * sigma));
            let hb: [u8; FRAME_BITS] = core::array::from_fn(|t| u8::from(rx[t] > 0.0));
            let h = fec::decode_frame(&hb);
            let s = fec::decode_frame_soft(&llr);
            e_hist_h += h.error_total() as f64;
            e_hist_s += s.error_total() as f64;
            hard.push((h, h.info[..4] == info[..4]));
            soft.push((s, s.info[..4] == info[..4]));
        }
        let pct = |x: u32| 100.0 * x as f64 / n as f64;
        println!(
            "\n## Eb/N0 {ebn0_db}dB（{n} フレーム、εT の平均 硬 {:.2} / 軟 {:.2}、û0..û3 が正しい割合 硬 {:.1}% / 軟 {:.1}%）",
            e_hist_h / n as f64,
            e_hist_s / n as f64,
            pct(hard.iter().filter(|x| x.1).count() as u32),
            pct(soft.iter().filter(|x| x.1).count() as u32)
        );
        println!("| 誤り訂正 | 規則 | 通常（正） | 通常（誤） | 繰り返し | 消音（εR） |");
        println!("|---|---|---:|---:|---:|---:|");
        let t = tally(&hard, RepeatRule::STANDARD);
        println!(
            "| 硬 | 規格 | {:.1}% | {:.2}% | {:.1}% | {:.1}% |",
            pct(t[0]),
            pct(t[1]),
            pct(t[2]),
            pct(t[3])
        );
        for (name, rule) in &rules {
            let t = tally(&soft, *rule);
            println!(
                "| 軟 | {name} | {:.1}% | {:.2}% | {:.1}% | {:.1}% |",
                pct(t[0]),
                pct(t[1]),
                pct(t[2]),
                pct(t[3])
            );
        }
    }
}
