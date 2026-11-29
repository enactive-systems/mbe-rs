//! D-STAR（AMBE 3600x2400）の誤り訂正と繰り返しの規則を、合成の BPSK・AWGN で比べる測定（課題 B2 の半速度の測定と同じ作法）。
//!
//! 使い方: `cargo run --release -p mbe --example dstar_fec_rules [-- 枚数]`
//! （`MBE_DSTAR_REF` があれば greyfox の実チップのフレーム `*.ambe` の音声ビットも素材に使う。データだけを読む）
//!
//! D-STAR の受信の軟値（GMSK の検波の出力）は手元に無いので、送る 72 ビットを BPSK（±1）にして AWGN を足し、LLR = 2r/σ² を
//! `fec::decode_soft` へ渡す。Eb/N0 は音声 48 ビットあたり（Es/N0 = Eb/N0 · 48/72）。「正しい」は保護した 24 ビット（s0..s23 = ĉ0・ĉ1 の
//! データ）が送ったものと一致すること（保護なしの 24 ビットは規則と関係なく生の誤りが入る）。
//!
//! 規則ごとに 2 つの数え方をする:
//! - 語ごと（規則だけ）: 正しく通る / 誤って通る / 正しいのに捨てる。
//! - 復号器と同じ判定の列（ε_R = 0.95 ε_R + (0.05/48) ε_T、ε_R > 0.096 で消音。連続の無効による消音は数えない）:
//!   通常（正）/ 通常（誤）/ 繰り返し / 消音。
//!
//! 素材: 乱数の 48 ビット（b0 < 120 の音声）と、実チップが符号化したフレーム（誤りの無い 72 ビットを硬判定で戻した音声ビット）。
//! 実フレームは û0 の値の分布（ピッチと利得）が実際の音声に近く、ĉ1 の PN のマスクの分布も実際に近い。

use mbe::dstar::decoder::RepeatRule;
use mbe::dstar::fec::{self, CHANNEL_BITS, FecResult, SPEECH_BITS};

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

/// 規則: 名前と「捨てるか」。
type Rule = (&'static str, fn(&FecResult) -> bool);

fn std_hard(f: &FecResult) -> bool {
    f.uncorrectable[0]
        || f.uncorrectable[1]
        || RepeatRule::STANDARD.rejects(f.errors[0], f.error_total())
}
fn std_soft(f: &FecResult) -> bool {
    RepeatRule::STANDARD.rejects(f.errors[0], f.error_total())
}
fn std_soft_unc(f: &FecResult) -> bool {
    f.uncorrectable[0] || f.uncorrectable[1] || std_soft(f)
}
fn soft_537(f: &FecResult) -> bool {
    RepeatRule {
        e0: 5,
        e0_pair: 3,
        et_pair: 7,
    }
    .rejects(f.errors[0], f.error_total())
}
fn soft_638(f: &FecResult) -> bool {
    RepeatRule::SOFT.rejects(f.errors[0], f.error_total())
}
fn soft_639(f: &FecResult) -> bool {
    RepeatRule {
        e0: 6,
        e0_pair: 3,
        et_pair: 9,
    }
    .rejects(f.errors[0], f.error_total())
}
fn soft_6310(f: &FecResult) -> bool {
    RepeatRule {
        e0: 6,
        e0_pair: 3,
        et_pair: 10,
    }
    .rejects(f.errors[0], f.error_total())
}
fn soft_6_only(f: &FecResult) -> bool {
    f.errors[0] >= 6
}
fn soft_638_c1(f: &FecResult) -> bool {
    soft_638(f) || f.errors[1] >= 6
}
fn soft_738(f: &FecResult) -> bool {
    RepeatRule {
        e0: 7,
        e0_pair: 3,
        et_pair: 8,
    }
    .rejects(f.errors[0], f.error_total())
}

const SOFT_RULES: [Rule; 9] = [
    ("規格（軟の ε）", std_soft),
    ("規格 + 距離≥4 の訂正不能", std_soft_unc),
    ("(5,3,7)", soft_537),
    ("**SOFT (6,3,8)**", soft_638),
    ("(6,3,9)", soft_639),
    ("(6,3,10)", soft_6310),
    ("(7,3,8)", soft_738),
    ("SOFT + ε1≥6", soft_638_c1),
    ("ε0≥6 だけ", soft_6_only),
];

fn per_word(stream: &[(FecResult, bool)], rejects: fn(&FecResult) -> bool) -> [u32; 3] {
    let mut t = [0u32; 3];
    for (f, ok) in stream {
        match (rejects(f), *ok) {
            (false, true) => t[0] += 1,
            (false, false) => t[1] += 1,
            (true, true) => t[2] += 1,
            (true, false) => {}
        }
    }
    t
}

fn decoder_tally(stream: &[(FecResult, bool)], rejects: fn(&FecResult) -> bool) -> [u32; 4] {
    let mut e_r = 0.0f32;
    let mut t = [0u32; 4];
    for (f, ok) in stream {
        e_r = 0.95 * e_r + mbe::dstar::decoder::ER_GAIN * f.error_total() as f32;
        if e_r > 0.096 {
            t[3] += 1;
        } else if rejects(f) {
            t[2] += 1;
        } else if *ok {
            t[0] += 1;
        } else {
            t[1] += 1;
        }
    }
    t
}

fn random_speech(r: &mut Rng) -> [u8; SPEECH_BITS] {
    loop {
        let s: [u8; SPEECH_BITS] = core::array::from_fn(|_| (r.next() & 1) as u8);
        if mbe::dstar::frame::Fields::from_bits(&s).b0 < 120 {
            return s;
        }
    }
}

fn chip_speech() -> Vec<[u8; SPEECH_BITS]> {
    let Some(dir) = std::env::var_os("MBE_DSTAR_REF").map(std::path::PathBuf::from) else {
        return Vec::new();
    };
    let mut out = Vec::new();
    for name in [
        "dstar_en_US_ircddbgateway.ambe",
        "dstar_male_harvard_chip.ambe",
        "dstar_female_harvard_chip.ambe",
    ] {
        let Ok(d) = std::fs::read(dir.join(name)) else {
            continue;
        };
        let off = if d.starts_with(b"AMBE") { 4 } else { 0 };
        for f in d[off..].as_chunks::<9>().0 {
            let r = fec::decode_bytes(f);
            if r.error_total() == 0 && !r.uncorrectable.iter().any(|&b| b) {
                out.push(r.speech);
            }
        }
    }
    out
}

fn run(label: &str, src: &dyn Fn(usize, &mut Rng) -> [u8; SPEECH_BITS], n: usize) {
    for ebn0_db in [1.0f32, 2.0, 3.0, 4.0, 5.0, 6.0] {
        let es_n0 = 10f32.powf(ebn0_db / 10.0) * 48.0 / 72.0;
        let sigma = (1.0 / (2.0 * es_n0)).sqrt();
        let mut r = Rng(0xd57a + (ebn0_db * 10.0) as u64);
        let (mut hard, mut soft) = (Vec::with_capacity(n), Vec::with_capacity(n));
        for i in 0..n {
            let s = src(i, &mut r);
            let ch = fec::encode(&s);
            let rx: [f32; CHANNEL_BITS] =
                core::array::from_fn(|t| (if ch[t] == 1 { 1.0 } else { -1.0 }) + sigma * r.gauss());
            let llr: [f32; CHANNEL_BITS] = core::array::from_fn(|t| 2.0 * rx[t] / (sigma * sigma));
            let hb: [u8; CHANNEL_BITS] = core::array::from_fn(|t| u8::from(rx[t] > 0.0));
            let h = fec::decode(&hb);
            let so = fec::decode_soft(&llr);
            hard.push((h, h.speech[..24] == s[..24]));
            soft.push((so, so.speech[..24] == s[..24]));
        }
        let pct = |x: u32| 100.0 * x as f64 / n as f64;
        let ok = |v: &[(FecResult, bool)]| pct(v.iter().filter(|x| x.1).count() as u32);
        println!(
            "\n## {label}・Eb/N0 {ebn0_db}dB（{n} 語。保護 24 ビットが正しい割合 硬 {:.2}% / 軟 {:.2}%）",
            ok(&hard),
            ok(&soft)
        );
        println!(
            "| 誤り訂正 | 規則 | 正しく通る | 誤って通る | 正しいのに捨てる | 通常（正） | 通常（誤） | 繰り返し | 消音（εR） |"
        );
        println!("|---|---|---:|---:|---:|---:|---:|---:|---:|");
        let row = |name: &str,
                   kind: &str,
                   v: &[(FecResult, bool)],
                   rule: fn(&FecResult) -> bool| {
            let w = per_word(v, rule);
            let d = decoder_tally(v, rule);
            println!(
                "| {kind} | {name} | {:.2}% | {:.3}% | {:.2}% | {:.2}% | {:.3}% | {:.2}% | {:.2}% |",
                pct(w[0]),
                pct(w[1]),
                pct(w[2]),
                pct(d[0]),
                pct(d[1]),
                pct(d[2]),
                pct(d[3])
            );
        };
        row(
            "規格 + ĉ0/ĉ1 の訂正不能（硬判定の既定）",
            "硬",
            &hard,
            std_hard,
        );
        for (name, rule) in SOFT_RULES {
            row(name, "軟", &soft, rule);
        }
    }
}

fn main() {
    let n: usize = std::env::args()
        .nth(1)
        .map_or(20000, |v| v.parse().expect("枚数"));
    run("乱数の音声ビット", &|_, r| random_speech(r), n);
    let chip = chip_speech();
    if chip.is_empty() {
        println!("\n（MBE_DSTAR_REF が無いので実チップのフレームは使わない）");
        return;
    }
    println!(
        "\n実チップのフレーム {} 枚（誤り 0 のもの）を巡回して使う",
        chip.len()
    );
    run("実チップのフレーム", &|i, _| chip[i % chip.len()], n);
    whole_decoder_vs_chip_level();
}

/// 復号器全体: ircDDBGateway の素材（2970 枚）に BPSK の雑音を足して硬判定・軟判定で復号し、フレームごとの音量を
/// 実チップが誤りの無いフレームを復号した音量（`dstar_en_US_chip_level_db.txt`）と比べる（`tests/dstar_vs_chip.rs` と同じ選び方:
/// 誤りの無い欄で b0 < 124、チップの音量が最大 − 40dB 以上）。雑音の実現を 5 通り変えて平均する。
fn whole_decoder_vs_chip_level() {
    use mbe::dstar::decoder::{Decoder, FrameAction};
    let dir = std::path::PathBuf::from(std::env::var_os("MBE_DSTAR_REF").unwrap());
    let Ok(d) = std::fs::read(dir.join("dstar_en_US_ircddbgateway.ambe")) else {
        return;
    };
    let Ok(txt) = std::fs::read_to_string(dir.join("dstar_en_US_chip_level_db.txt")) else {
        return;
    };
    let chip: Vec<f64> = txt
        .lines()
        .filter(|l| !l.trim_start().starts_with('#') && !l.trim().is_empty())
        .map(|l| l.split_whitespace().next().unwrap().parse().unwrap())
        .collect();
    let off = if d.starts_with(b"AMBE") { 4 } else { 0 };
    let frames: Vec<[u8; 9]> = d[off..].as_chunks::<9>().0.to_vec();
    let top = chip.iter().cloned().fold(f64::MIN, f64::max);
    let level = |x: &[i16; 160]| {
        let e: f64 = x.iter().map(|&v| (v as f64).powi(2)).sum::<f64>() / 160.0;
        (10.0 * (e / (32768.0 * 32768.0)).max(1e-10).log10()).max(-100.0)
    };
    println!(
        "\n## 復号器全体（ircDDBGateway {} 枚、雑音の実現 5 通り）とチップの音量",
        frames.len()
    );
    println!("| Eb/N0 | 誤り訂正 | 平均の差 | 標準偏差 | 相関 | 通常 | 繰り返し | 消音 |");
    println!("|---|---|---:|---:|---:|---:|---:|---:|");
    for ebn0_db in [f32::INFINITY, 4.0, 3.0, 2.0, 1.5] {
        let es_n0 = 10f32.powf(ebn0_db / 10.0) * 48.0 / 72.0;
        let sigma = if ebn0_db.is_finite() {
            (1.0 / (2.0 * es_n0)).sqrt()
        } else {
            0.0
        };
        for soft in [false, true] {
            let (mut diffs, mut pairs) = (Vec::new(), Vec::new());
            let mut acts = [0usize; 3];
            for seed in 0..5u64 {
                let mut r = Rng(0xc41b + seed);
                let mut dec = Decoder::new();
                for (f, &c) in frames.iter().zip(&chip) {
                    let clean = fec::decode_bytes(f);
                    let ch = fec::bits_from_bytes(f);
                    let rx: [f32; CHANNEL_BITS] = core::array::from_fn(|t| {
                        (if ch[t] == 1 { 1.0 } else { -1.0 }) + sigma * r.gauss()
                    });
                    let o = if soft {
                        let llr: [f32; CHANNEL_BITS] = core::array::from_fn(|t| {
                            if sigma > 0.0 {
                                2.0 * rx[t] / (sigma * sigma)
                            } else {
                                8.0 * rx[t]
                            }
                        });
                        dec.decode_soft(&llr)
                    } else {
                        let hb: [u8; CHANNEL_BITS] =
                            core::array::from_fn(|t| u8::from(rx[t] > 0.0));
                        dec.decode_bits(&hb)
                    };
                    acts[match o.action {
                        FrameAction::Normal => 0,
                        FrameAction::Repeat => 1,
                        FrameAction::Mute => 2,
                    }] += 1;
                    let b0 = mbe::dstar::frame::Fields::from_bits(&clean.speech).b0;
                    if b0 < 124 && c >= top - 40.0 {
                        let l = level(&o.pcm);
                        diffs.push(l - c);
                        pairs.push((l, c));
                    }
                }
            }
            let n = diffs.len() as f64;
            let m = diffs.iter().sum::<f64>() / n;
            let sd = (diffs.iter().map(|v| (v - m).powi(2)).sum::<f64>() / n).sqrt();
            let (mx, my) = (
                pairs.iter().map(|p| p.0).sum::<f64>() / n,
                pairs.iter().map(|p| p.1).sum::<f64>() / n,
            );
            let cov: f64 = pairs.iter().map(|(x, y)| (x - mx) * (y - my)).sum();
            let vx: f64 = pairs.iter().map(|(x, _)| (x - mx).powi(2)).sum();
            let vy: f64 = pairs.iter().map(|(_, y)| (y - my).powi(2)).sum();
            let tot = acts.iter().sum::<usize>() as f64;
            println!(
                "| {ebn0_db} | {} | {m:+.2}dB | {sd:.2}dB | {:.4} | {:.1}% | {:.1}% | {:.1}% |",
                if soft { "軟" } else { "硬" },
                cov / (vx * vy).sqrt(),
                100.0 * acts[0] as f64 / tot,
                100.0 * acts[1] as f64 / tot,
                100.0 * acts[2] as f64 / tot
            );
        }
    }
}
