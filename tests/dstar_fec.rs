//! D-STAR の 72 ビットの音声フレームの誤り訂正（`dstar::fec`）。

use mbe::dstar::fec::{
    self, CHANNEL_BITS, INTERLEAVE, SPEECH_BITS, bits_from_bytes, bytes_from_bits, decode,
    decode_bytes, decode_soft, deinterleave, encode, encode_bytes, interleave, pn_mask,
};
use mbe::dstar::frame::{Fields, Frame, Rate, ToneFormat, unpack};

/// 再現できる乱数（xorshift64）。
struct Rng(u64);
impl Rng {
    fn next(&mut self) -> u64 {
        let mut x = self.0;
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        self.0 = x;
        x
    }
    fn speech(&mut self) -> [u8; SPEECH_BITS] {
        core::array::from_fn(|_| (self.next() & 1) as u8)
    }
}

/// 公開の D-STAR の無音フレーム（JARL の D-STAR 規格の「音声の無音パターン」9E 8D 32 88 26 1A 3F 61 E8）は、
/// 導いた並びで ĉ0・ĉ1 とも誤り 0 になり、b0 = 124（背景雑音のフレーム）と読める。並びの独立な検算。
#[test]
fn dstar_silence_pattern_decodes_without_errors() {
    let f = decode_bytes(&[0x9e, 0x8d, 0x32, 0x88, 0x26, 0x1a, 0x3f, 0x61, 0xe8]);
    assert_eq!(f.errors, [0, 0]);
    assert_eq!(f.uncorrectable, [false, false]);
    let fields = Fields::from_bits(&f.speech);
    assert_eq!(fields.b0, 124);
    assert_eq!(fields.b2, 4, "利得の小さいフレーム");
    assert!(matches!(
        unpack(&f.speech, Rate::R2400, ToneFormat::default()),
        Frame::Noise(_)
    ));
}

/// 白色化の先頭 23 ビットは半速度（BABA-1 §5.3 の m̂1、mbelib の D-STAR の式と同じ）と全 4096 個の û0 で一致し、
/// D-STAR はさらに 24 番目のビットを ĉ1 の拡張パリティに掛ける。
#[test]
fn pn_mask_extends_the_halfrate_modulation_by_one_bit() {
    for u0 in 0..4096u16 {
        assert_eq!(
            pn_mask(u0) >> 1,
            mbe::halfrate::fec::modulation_masks(u0)[1],
            "û0 = {u0}"
        );
    }
}

#[test]
fn interleave_round_trips() {
    let mut r = Rng(0x1234_5678_9abc_def1);
    for _ in 0..200 {
        let w = [
            (r.next() & 0xff_ffff) as u32,
            (r.next() & 0xff_ffff) as u32,
            (r.next() & 0xff_ffff) as u32,
        ];
        assert_eq!(deinterleave(&interleave(&w)), w);
        let ch = interleave(&w);
        assert_eq!(bits_from_bytes(&bytes_from_bits(&ch)), ch);
    }
}

#[test]
fn clean_frames_round_trip() {
    let mut r = Rng(42);
    for _ in 0..500 {
        let s = r.speech();
        let f = decode(&encode(&s));
        assert_eq!(f.speech, s);
        assert_eq!(f.errors, [0, 0]);
        assert_eq!(fec::decode_bytes(&encode_bytes(&s)).speech, s);
    }
}

/// 語の位置（0 = ĉ0、1 = ĉ1）ごとの空中のビットの番号。
fn positions(word: u8) -> Vec<usize> {
    (0..CHANNEL_BITS)
        .filter(|&k| INTERLEAVE[k].0 == word)
        .collect()
}

/// ĉ0・ĉ1 はそれぞれ 3 誤りまで直し、4 誤りを検出する（ĉ1 は PN を外してから）。ĉ2 は保護なし。
#[test]
fn each_golay_word_corrects_three_and_detects_four() {
    let mut r = Rng(7);
    for word in 0..2u8 {
        let pos = positions(word);
        for n in 1..=4usize {
            for _ in 0..300 {
                let s = r.speech();
                let mut ch = encode(&s);
                let mut picked = Vec::new();
                while picked.len() < n {
                    let p = pos[(r.next() % 24) as usize];
                    if !picked.contains(&p) {
                        picked.push(p);
                    }
                }
                for &p in &picked {
                    ch[p] ^= 1;
                }
                let f = decode(&ch);
                if n <= 3 {
                    assert_eq!(f.speech, s, "語 {word}・誤り {n}");
                    assert_eq!(f.errors[word as usize] as usize, n);
                    assert!(!f.uncorrectable[word as usize]);
                } else {
                    assert!(
                        f.uncorrectable[word as usize],
                        "語 {word} の 4 誤りを検出する"
                    );
                }
            }
        }
    }
}

/// 軟判定: 確かな ĉ0・ĉ1 の 4 ビットを弱く反転したフレームを直す（硬判定では訂正不能）。
#[test]
fn soft_decision_corrects_four_weak_errors_per_word() {
    let mut r = Rng(99);
    for word in 0..2u8 {
        let pos = positions(word);
        for _ in 0..200 {
            let s = r.speech();
            let ch = encode(&s);
            let mut llr: [f32; CHANNEL_BITS] =
                core::array::from_fn(|k| if ch[k] == 1 { 4.0 } else { -4.0 });
            let mut picked = Vec::new();
            while picked.len() < 4 {
                let p = pos[(r.next() % 24) as usize];
                if !picked.contains(&p) {
                    picked.push(p);
                }
            }
            for &p in &picked {
                llr[p] = -0.3 * llr[p].signum();
            }
            let hard: [u8; CHANNEL_BITS] = core::array::from_fn(|k| u8::from(llr[k] > 0.0));
            assert!(decode(&hard).uncorrectable[word as usize]);
            let f = decode_soft(&llr);
            assert!(f.soft);
            assert_eq!(f.speech, s, "語 {word}");
            assert_eq!(f.errors[word as usize], 4);
        }
    }
}

/// 保護なしの 24 ビットの誤りはそのまま音声ビットに出る（ĉ0・ĉ1 の訂正数は 0）。
#[test]
fn unprotected_bits_pass_through() {
    let mut r = Rng(5);
    let pos = positions(2);
    assert_eq!(pos.len(), 24);
    for &p in &pos {
        let s = r.speech();
        let mut ch = encode(&s);
        ch[p] ^= 1;
        let f = decode(&ch);
        assert_eq!(f.errors, [0, 0]);
        let diff: Vec<usize> = (0..SPEECH_BITS).filter(|&i| f.speech[i] != s[i]).collect();
        assert_eq!(diff.len(), 1);
        assert!(diff[0] >= 24, "保護なしは s24..s47");
    }
}

/// 軟判定の繰り返しの規則（`RepeatRule::SOFT` = ε0 ≥ 6、または ε0 ≥ 3 かつ ε_T ≥ 8。半速度の課題 B2 と同じ閾値）が D-STAR の符号
/// （拡張 Golay 2 本）でも使えること。BPSK・AWGN（Eb/N0 は音声 48 ビットあたり）、「正しい」は保護した 24 ビットの一致。
/// `examples/dstar_fec_rules.rs` の 2 万語の測定（2dB: 硬判定 + 規格 79.6 / 1.97 / 4.4%、軟 + SOFT 96.7 / 0.86 / 1.7%）の縮小版。
#[test]
fn soft_repeat_rule_keeps_correct_words() {
    use mbe::dstar::decoder::RepeatRule;
    let gauss = |r: &mut Rng| {
        let u = |r: &mut Rng| ((r.next() >> 40) as f32 + 0.5) / (1u64 << 24) as f32;
        let (u1, u2) = (u(r), u(r));
        (-2.0 * u1.ln()).sqrt() * (std::f32::consts::TAU * u2).cos()
    };
    let n = 6000u32;
    for (ebn0_db, seed) in [(2.0f32, 11u64), (3.0, 12)] {
        let sigma = (1.0 / (2.0 * 10f32.powf(ebn0_db / 10.0) * 48.0 / 72.0)).sqrt();
        let mut r = Rng(0x5eed_0000 + seed);
        // [正しく通る, 誤って通る, 正しいのに捨てる] × [硬 + 規格, 軟 + 規格, 軟 + SOFT]
        let mut t = [[0u32; 3]; 3];
        for _ in 0..n {
            let s = r.speech();
            let ch = encode(&s);
            let rx: [f32; CHANNEL_BITS] = core::array::from_fn(|k| {
                (if ch[k] == 1 { 1.0 } else { -1.0 }) + sigma * gauss(&mut r)
            });
            let llr: [f32; CHANNEL_BITS] = core::array::from_fn(|k| 2.0 * rx[k] / (sigma * sigma));
            let h = decode(&core::array::from_fn(|k| u8::from(rx[k] > 0.0)));
            let so = decode_soft(&llr);
            let cases = [
                (
                    &h,
                    h.uncorrectable[0]
                        || h.uncorrectable[1]
                        || RepeatRule::STANDARD.rejects(h.errors[0], h.error_total()),
                ),
                (
                    &so,
                    RepeatRule::STANDARD.rejects(so.errors[0], so.error_total()),
                ),
                (
                    &so,
                    RepeatRule::SOFT.rejects(so.errors[0], so.error_total()),
                ),
            ];
            for (k, (f, rej)) in cases.into_iter().enumerate() {
                let ok = f.speech[..24] == s[..24];
                match (rej, ok) {
                    (false, true) => t[k][0] += 1,
                    (false, false) => t[k][1] += 1,
                    (true, true) => t[k][2] += 1,
                    _ => {}
                }
            }
        }
        let pct = |x: u32| 100.0 * x as f64 / n as f64;
        eprintln!(
            "{ebn0_db}dB: 硬 + 規格 {:?} / 軟 + 規格 {:?} / 軟 + SOFT {:?}",
            t[0], t[1], t[2]
        );
        assert!(pct(t[2][2]) < 3.0, "SOFT の正しい語の捨て");
        assert!(
            t[1][2] > 3 * t[2][2],
            "規格の閾値は軟判定の正しい語を多く捨てる"
        );
        let gain = if ebn0_db < 2.5 { 10.0 } else { 5.0 };
        assert!(pct(t[2][0]) > pct(t[0][0]) + gain, "正しく通る語");
        assert!(
            2 * t[2][1] < t[0][1],
            "誤って通る語は硬判定 + 規格の半分未満"
        );
    }
}
