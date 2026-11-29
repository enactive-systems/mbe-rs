//! 第 3 期 課題 H の 2: D-STAR（AMBE 3600x2400）の過渡のフレームの音量の差の切り分け用に、フレームごとの値を TSV に書く。
//! 列: frame level_dbfs b0 l voiced_frac gamma mean_log2 shape_db energy_db
//! - gamma: 利得 γ（log2）、mean_log2: 合成に使った振幅の log2 の平均、
//! - shape_db: 10 log10(mean_l M̄l²) − 20 log10(2^mean_log2)（同じ平均の対数振幅で形が平らなときに比べたエネルギーの増え。形の分散の量）
//! - energy_db: 10 log10(Σ M̄l²)
//!
//! 使い方: `cargo run --release -p mbe --example hb_dstar_probe -- <ambe> <out.tsv>`（`.ambe` は 9 バイトのフレームの列）
#[path = "../tests/support/dstar_ref.rs"]
mod dstar_ref;

use mbe::dstar::decoder::Decoder;
use std::io::Write;

fn main() {
    let a: Vec<String> = std::env::args().collect();
    let frames = dstar_ref::read_ambe(std::path::Path::new(&a[1]));
    let mut dec = Decoder::default();
    let mut out = std::io::BufWriter::new(std::fs::File::create(&a[2]).expect("出力"));
    writeln!(
        out,
        "frame\tlevel_dbfs\tb0\tl\tvoiced_frac\tgamma\tmean_log2\tshape_db\tenergy_db"
    )
    .unwrap();
    for (i, f) in frames.iter().enumerate() {
        let o = dec.decode_bytes(f);
        let p = &o.synthesized;
        let l = p.l.max(1);
        let vf = (1..=l).filter(|&k| p.voiced[k]).count() as f64 / l as f64;
        let pos: Vec<f64> = (1..=l)
            .map(|k| p.m[k] as f64)
            .filter(|&m| m > 0.0)
            .collect();
        let (mean_log2, shape, energy) = if pos.is_empty() {
            (f64::NAN, f64::NAN, f64::NAN)
        } else {
            let ml = pos.iter().map(|m| m.log2()).sum::<f64>() / pos.len() as f64;
            let e = pos.iter().map(|m| m * m).sum::<f64>();
            let shape = 10.0 * (e / pos.len() as f64).log10() - 20.0 * ml * 2f64.log10();
            (ml, shape, 10.0 * e.log10())
        };
        writeln!(
            out,
            "{i}\t{:.3}\t{}\t{}\t{:.4}\t{:.4}\t{:.4}\t{:.3}\t{:.3}",
            dstar_ref::level_dbfs(&o.pcm),
            o.fields.b0,
            p.l,
            vf,
            p.gamma,
            mean_log2,
            shape,
            energy
        )
        .unwrap();
    }
}
