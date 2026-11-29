//! mbelib（ISC）の IMBE の誤り訂正とパラメータ復号を外から動かした結果と、本クレートの復号を突き合わせる（試験には入れていない検算）。
//!
//! 1. `cargo run -p mbe --example imbe_mbelib_check -- gen <N> frames.txt` — 乱数の欄から作った符号ベクトル（誤りを少し入れる）を 1 行 8 個の 10 進で書く。
//! 2. mbelib をスクラッチでビルドしたハーネス（`mbe_eccImbe7200x4400C0` → `mbe_demodulateImbe7200x4400Data` → `mbe_eccImbe7200x4400Data`
//!    → `mbe_decodeImbe4400Parms`、無効でなければ `mbe_moveMbeParms`）に frames.txt を通し、1 行に
//!    「ε0 ε_T 無効 ω0 L K ṽ1..ṽL log2M̃1..log2M̃L」を書かせる。
//! 3. `cargo run -p mbe --example imbe_mbelib_check -- compare frames.txt mbelib.txt` — 同じフレームを本クレートで復号して比べる。
//!
//! 出自の記録は PROVENANCE 第 2 期 課題 C。

use mbe::imbe::frame::{field_widths, fields_from, l_from_b0, pack, unpack};
use mbe::imbe::params::ParamDecoder;
use mbe::imbe::{ImbeFrame, fec};
use std::io::Write;

struct Rng(u64);
impl Rng {
    fn next(&mut self) -> u64 {
        self.0 ^= self.0 >> 12;
        self.0 ^= self.0 << 25;
        self.0 ^= self.0 >> 27;
        self.0.wrapping_mul(0x2545_f491_4f6c_dd1d)
    }
}

fn generate(n: usize, path: &str, with_errors: bool) {
    let mut r = Rng(0x5eed_1234);
    let mut out = std::io::BufWriter::new(std::fs::File::create(path).unwrap());
    for k in 0..n {
        // 1/16 は b0 が予約の値（208..=255）
        let b0 = if k % 16 == 15 {
            208 + (r.next() % 48) as u16
        } else {
            (r.next() % 208) as u16
        };
        let info = if b0 > 207 {
            let mut info: [u16; 8] =
                core::array::from_fn(|i| (r.next() as u16) & ((1 << mbe::imbe::U_WIDTHS[i]) - 1));
            info[0] = (info[0] & 0x3f) | ((b0 >> 2) << 6);
            info[7] = (info[7] & !0b110) | ((b0 & 3) << 1);
            info
        } else {
            let w = field_widths(l_from_b0(b0 as u8));
            let rest: Vec<u16> = (0..60)
                .map(|m| {
                    let wm = w.get(m).copied().unwrap_or(0);
                    if wm == 0 {
                        0
                    } else {
                        (r.next() as u16) & ((1u32 << wm) - 1) as u16
                    }
                })
                .collect();
            pack(&fields_from(b0 as u8, &rest))
        };
        let mut c = fec::encode(info);
        // 誤り: 半分のフレームに 0..=4 個（c0 にも入る）
        if with_errors && k % 2 == 1 {
            for _ in 0..(r.next() % 5) {
                let j = (r.next() % 8) as usize;
                c[j] ^= 1 << (r.next() % mbe::imbe::C_WIDTHS[j] as u64);
            }
        }
        writeln!(
            out,
            "{}",
            c.iter()
                .map(|x| x.to_string())
                .collect::<Vec<_>>()
                .join(" ")
        )
        .unwrap();
    }
}

fn compare(frames: &str, theirs: &str) {
    let frames = std::fs::read_to_string(frames).unwrap();
    let theirs = std::fs::read_to_string(theirs).unwrap();
    let mut dec = ParamDecoder::new();
    let (mut n, mut voice, mut e_same, mut e_diff_examples) = (0, 0, 0, Vec::new());
    let (mut worst, mut worst_rel) = (0f64, 0f64);
    let mut mismatched_fields = 0;
    for (fl, tl) in frames.lines().zip(theirs.lines()) {
        let c: Vec<u32> = fl.split_whitespace().map(|x| x.parse().unwrap()).collect();
        let t: Vec<f64> = tl.split_whitespace().map(|x| x.parse().unwrap()).collect();
        let c: [u32; 8] = c.try_into().unwrap();
        let f = fec::decode(c);
        let (e0, et, bad) = (t[0] as u32, t[1] as u32, t[2] != 0.0);
        if e0 == f.errors[0] as u32 && et == f.error_total() {
            e_same += 1;
        } else if e_diff_examples.len() < 5 {
            e_diff_examples.push((n, f.errors, e0, et));
        }
        match unpack(f.info) {
            ImbeFrame::Voice(v) => {
                assert!(!bad, "frame {n}: mbelib は無効、本クレートは音声");
                let p = dec.decode_voice(&v);
                let (w0, l, k) = (t[3], t[4] as usize, t[5] as usize);
                assert_eq!(l, p.l, "frame {n} L");
                assert_eq!(k, mbe::imbe::frame::k_from_l(l), "frame {n} K");
                assert!((w0 - p.w0 as f64).abs() < 1e-6, "frame {n} ω0");
                for i in 1..=l {
                    if (t[5 + i] != 0.0) != p.voiced[i] {
                        mismatched_fields += 1;
                    }
                    let a = t[5 + l + i];
                    let b = p.log2_m[i] as f64;
                    worst = worst.max((a - b).abs());
                    worst_rel = worst_rel.max((a - b).abs() / a.abs().max(b.abs()).max(1e-9));
                }
                voice += 1;
            }
            _ => assert!(bad, "frame {n}: 本クレートは無効、mbelib は音声"),
        }
        n += 1;
    }
    println!(
        "{n} フレーム（音声 {voice}）: ε0・ε_T の一致 {e_same}/{n}、ṽl の食い違い {mismatched_fields}、log2 M̃l の差の最大 {worst:.3e}（相対 {worst_rel:.3e}）"
    );
    for (k, ours, e0, et) in e_diff_examples {
        println!("  ε が違う例: frame {k} 本クレート {ours:?}、mbelib ε0 = {e0}・ε_T = {et}");
    }
}

/// 本クレートの誤り訂正の後の û0..û7（88 ビット、MSB から）と ε を 1 行ずつ書く（mbelib の imbe_d と比べる用）。
fn bits(frames: &str) {
    for fl in std::fs::read_to_string(frames).unwrap().lines() {
        let c: Vec<u32> = fl.split_whitespace().map(|x| x.parse().unwrap()).collect();
        let f = fec::decode(c.try_into().unwrap());
        let mut s = String::new();
        for (i, &u) in f.info.iter().enumerate() {
            let w = mbe::imbe::U_WIDTHS[i];
            for b in (0..w).rev() {
                s.push(if (u >> b) & 1 == 1 { '1' } else { '0' });
            }
        }
        println!("{s} {:?}", f.errors);
    }
}

fn main() {
    let a: Vec<String> = std::env::args().collect();
    match a.get(1).map(|s| s.as_str()) {
        Some("gen") => generate(
            a[2].parse().unwrap(),
            &a[3],
            a.get(4).map(|s| s.as_str()) != Some("clean"),
        ),
        Some("compare") => compare(&a[2], &a[3]),
        Some("bits") => bits(&a[2]),
        _ => eprintln!(
            "使い方: imbe_mbelib_check gen <N> frames.txt [clean] | compare frames.txt mbelib.txt"
        ),
    }
}
