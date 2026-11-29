//! D-STAR の `.ambe`（9 バイトのフレームの列）を mbe で復号し、フレームごとの値を TSV に書く（チップの音量との比べ合わせの素材）。
//! 使い方: dstar_levels <ambe> <out.tsv> [gain=diff|apdiff|abs] [uv=倍率] [pitch=chip|ambeplus] [l=chip|mbelib] [wav=path]
//! 列: frame level_dbfs b0 b1 b2 l f0 voiced_frac action
#[path = "../tests/support/dstar_ref.rs"]
mod dstar_ref;

use mbe::dstar::decoder::{Decoder, FrameAction};
use mbe::dstar::frame::ToneFormat;
use mbe::dstar::params::{GainMode, LRule, ParamConfig, PitchLaw};
use std::io::Write;

fn main() {
    let args: Vec<String> = std::env::args().collect();
    if args.len() < 3 {
        eprintln!(
            "usage: dstar_levels <ambe> <out.tsv> [gain=..] [uv=..] [pitch=..] [l=..] [wav=..]"
        );
        std::process::exit(2);
    }
    let mut cfg = ParamConfig::default();
    let mut wav = None;
    for a in &args[3..] {
        let (k, v) = a.split_once('=').expect("key=value");
        match k {
            "gain" => {
                cfg.gain = match v {
                    "diff" => GainMode::Differential,
                    "apdiff" => GainMode::DifferentialApGain,
                    "abs" => GainMode::Absolute,
                    _ => panic!("gain"),
                }
            }
            "uv" => cfg.unvoiced_scale = v.parse().expect("uv"),
            "pitch" => {
                cfg.pitch = match v {
                    "chip" => PitchLaw::Chip,
                    "ambeplus" => PitchLaw::AmbePlus,
                    _ => panic!("pitch"),
                }
            }
            "l" => {
                cfg.l_rule = match v {
                    "chip" => LRule::Chip,
                    "mbelib" => LRule::Mbelib,
                    _ => panic!("l"),
                }
            }
            "wav" => wav = Some(v.to_string()),
            _ => panic!("不明な引数 {k}"),
        }
    }
    let frames = dstar_ref::read_ambe(std::path::Path::new(&args[1]));
    let mut dec = Decoder::with_config(cfg, ToneFormat::default());
    let mut out = std::io::BufWriter::new(std::fs::File::create(&args[2]).expect("出力"));
    let mut pcm_all = Vec::new();
    writeln!(
        out,
        "frame\tlevel_dbfs\tb0\tb1\tb2\tl\tf0\tvoiced_frac\taction"
    )
    .unwrap();
    for (i, f) in frames.iter().enumerate() {
        let o = dec.decode_bytes(f);
        let p = &o.synthesized;
        let vf = (1..=p.l).filter(|&k| p.voiced[k]).count() as f64 / p.l as f64;
        let act = match o.action {
            FrameAction::Normal => "N",
            FrameAction::Repeat => "R",
            FrameAction::Mute => "M",
        };
        writeln!(
            out,
            "{i}\t{:.3}\t{}\t{}\t{}\t{}\t{:.6}\t{:.4}\t{act}",
            dstar_ref::level_dbfs(&o.pcm),
            o.fields.b0,
            o.fields.b1,
            o.fields.b2,
            p.l,
            p.w0 / (2.0 * std::f32::consts::PI),
            vf
        )
        .unwrap();
        pcm_all.extend_from_slice(&o.pcm);
    }
    if let Some(w) = wav {
        let mut b = Vec::new();
        let data = (pcm_all.len() * 2) as u32;
        b.extend_from_slice(b"RIFF");
        b.extend_from_slice(&(36 + data).to_le_bytes());
        b.extend_from_slice(b"WAVEfmt ");
        b.extend_from_slice(&16u32.to_le_bytes());
        b.extend_from_slice(&1u16.to_le_bytes());
        b.extend_from_slice(&1u16.to_le_bytes());
        b.extend_from_slice(&8000u32.to_le_bytes());
        b.extend_from_slice(&16000u32.to_le_bytes());
        b.extend_from_slice(&2u16.to_le_bytes());
        b.extend_from_slice(&16u16.to_le_bytes());
        b.extend_from_slice(b"data");
        b.extend_from_slice(&data.to_le_bytes());
        for s in &pcm_all {
            b.extend_from_slice(&s.to_le_bytes());
        }
        std::fs::write(w, b).expect("WAV");
    }
}
