//! 符号器の量子化（`imbe::quantize`・`halfrate::quantize`）と符号化の経路の往復。
//!
//! - 量子化は復号の逆: 乱数の欄 → 復号器のパラメータ → 同じ記憶で量子化し直すと、同じ欄（半速度の b1 は同じ有声/無声の並びになる値）に戻る。
//! - 符号化の経路: `Encoder::encode_params` の符号ベクトル・チャネルのビットを誤り訂正と並べ替えで戻すと、誤り 0 で同じ欄になり、
//!   通しの復号器（`Decoder`）が符号器の記録したパラメータを再構成する。
//! - 量子化の誤差: 音声に似た滑らかな包絡の列で、復号した log2 M̃l と量子化に渡した log2 M̂l の差の RMS。
use mbe::analysis::LOG2_FLOOR;
use mbe::halfrate;
use mbe::imbe;
use mbe::types::{MAX_L, MbeParams, ParamKind};

/// xorshift64*（試験の乱数）。
struct Rng(u64);

impl Rng {
    fn next(&mut self) -> u64 {
        self.0 ^= self.0 >> 12;
        self.0 ^= self.0 << 25;
        self.0 ^= self.0 >> 27;
        self.0.wrapping_mul(0x2545_f491_4f6c_dd1d)
    }
    fn below(&mut self, n: u64) -> u64 {
        self.next() % n
    }
    fn unit(&mut self) -> f32 {
        (self.next() >> 40) as f32 / (1u64 << 24) as f32
    }
}

/// 乱数の欄 → 復号 → 量子化し直すと同じ欄。log2 M̃l が下限（`LOG2_FLOOR`）を割るフレームは量子化が下を切るので数えない。
#[test]
fn imbe_quantizer_inverts_the_decoder() {
    let mut rng = Rng(0x1b3e_2026);
    let mut dec = imbe::params::ParamDecoder::new();
    let (mut checked, mut skipped) = (0, 0);
    for n in 0..4000 {
        let b0 = rng.below(208) as u8;
        let l = imbe::frame::l_from_b0(b0);
        let w = imbe::frame::field_widths(l);
        // 利得 b2 は付属書 E の上半分から（下半分だと log2 M̃l が下限を割るフレームが多い）
        let rest: Vec<u16> = (0..l + 3)
            .map(|m| match m {
                0 => 0,
                2 => 32 + rng.below(32) as u16,
                _ => (rng.next() as u16) & (((1u32 << w[m]) - 1) as u16),
            })
            .collect();
        let f = imbe::frame::fields_from(b0, &rest);
        let (prev, l_prev) = {
            let (a, b) = dec.memory();
            (*a, b)
        };
        let p = dec.decode_voice(&f);
        if p.log2_m[1..=l].iter().any(|&x| x < LOG2_FLOOR) {
            skipped += 1;
            continue;
        }
        let (q, _) = imbe::quantize::quantize(b0, &p, &prev, l_prev, f.sync());
        assert_eq!(q, f, "フレーム {n}（b0 = {b0}、L = {l}）");
        checked += 1;
    }
    eprintln!("全速度: 一致 {checked}、下限で除外 {skipped}");
    assert!(checked >= 3000, "除外が多すぎる: {skipped}");
}

/// 半速度: 乱数の欄 → 復号 → 量子化し直すと、b0・b2・b3・b4 は同じ値、b1・b5..b8 は同じ値か復号して同じになる値で、
/// 復号し直したパラメータは元と同じ（有声/無声は一致、M̃l は相対 1e-3 以内）。
#[test]
fn halfrate_quantizer_inverts_the_decoder() {
    let mut rng = Rng(0x2450_3600);
    let mut dec = halfrate::params::ParamDecoder::new();
    let mut mem = halfrate::quantize::Memory::new();
    let (mut checked, mut skipped, mut equivalent) = (0, 0, 0);
    for n in 0..4000 {
        let widths = halfrate::B_WIDTHS;
        let mut b = [0u16; 9];
        for (i, x) in b.iter_mut().enumerate() {
            *x = (rng.next() as u16) & ((1u16 << widths[i]) - 1);
        }
        b[0] = rng.below(120) as u16;
        // b2（差分の利得）は付属書 D の上半分から（記憶の γ が下がり続けないように）
        b[2] = 16 + rng.below(16) as u16;
        let f = halfrate::VoiceFields { b };
        let before = dec.clone();
        let mem_before = mem;
        let p = dec.decode_voice(&f);
        mem.update(&p);
        let l = p.l;
        if p.m[1..=l].iter().any(|&x| x.log2() < LOG2_FLOOR) {
            skipped += 1;
            continue;
        }
        let (q, _) = halfrate::quantize::quantize(b[0] as u8, &p, &mem_before);
        for i in [0, 2, 3, 4] {
            assert_eq!(q.b[i], f.b[i], "フレーム {n} の b{i}");
        }
        // b1 は付属書 B に同じ並びの行が複数ある。b5..b8 は Ĵi ≤ 2 なら使われず、Ĵi − 2 < 4 なら先頭の要素しか使われない
        // ⟹ 違う添字でも復号した値が同じならよい（下で確かめる）
        for i in [1, 5, 6, 7, 8] {
            if q.b[i] != f.b[i] {
                equivalent += 1;
            }
        }
        let p2 = before.clone().decode_voice(&q);
        assert_eq!(p2.voiced, p.voiced, "フレーム {n} の有声/無声");
        for idx in 1..=l {
            let r = p2.m[idx] / p.m[idx];
            assert!((r - 1.0).abs() < 1e-3, "フレーム {n} の M{idx}: {r}");
        }
        checked += 1;
    }
    eprintln!(
        "半速度: 一致 {checked}、下限で除外 {skipped}、同値の別の添字（b1・b5..b8 の延べ）{equivalent}"
    );
    assert!(checked >= 3000, "除外が多すぎる: {skipped}");
}

/// 音声に似たパラメータの列: ピッチは 80〜250Hz を緩く動き、包絡は 2 つの山の滑らかな形、帯の有声/無声は低い帯ほど有声。
fn speech_like(n: usize, seed: u64) -> Vec<MbeParams> {
    let mut rng = Rng(seed);
    let mut f0 = 140.0f32;
    let mut level = 7.0f32;
    (0..n)
        .map(|_| {
            f0 = (f0 * (1.0 + 0.04 * (rng.unit() - 0.5))).clamp(80.0, 250.0);
            level = (level + 0.6 * (rng.unit() - 0.5)).clamp(3.0, 10.0);
            let w0 = 2.0 * core::f32::consts::PI * f0 / 8000.0;
            let l = mbe::analysis::harmonics_of(w0 as f64);
            let f1 = 500.0 + 300.0 * rng.unit();
            let f2 = 1500.0 + 600.0 * rng.unit();
            let cut = 0.3 + 0.7 * rng.unit();
            let mut voiced = [false; MAX_L + 1];
            let mut m = [0.0f32; MAX_L + 1];
            let mut log2_m = [0.0f32; MAX_L + 1];
            for idx in 1..=l {
                let f = idx as f32 * f0;
                let env = level - f / 900.0
                    + 2.0 * (-((f - f1) / 250.0).powi(2)).exp()
                    + 1.5 * (-((f - f2) / 350.0).powi(2)).exp();
                log2_m[idx] = env;
                m[idx] = env.exp2();
                voiced[idx] = (idx as f32) < cut * l as f32;
            }
            MbeParams {
                kind: ParamKind::Voice,
                w0,
                l,
                voiced,
                log2_m,
                m,
                gamma: 0.0,
            }
        })
        .collect()
}

/// 全速度: 符号ベクトル → 誤り訂正 → 並べ替えの逆で同じ欄に戻り、通しの復号器が符号器の記録したパラメータを再構成する。
/// あわせて量子化の誤差（復号した log2 M̃l − 渡した log2 M̂l の RMS、dB）を測る。
///
/// 測定（2026-11-21、600 フレーム、seed 0x5eed）: RMS 誤差 1.07dB（試験は 2dB 未満を求める）。
#[test]
fn imbe_encoder_bits_decode_to_the_same_fields() {
    let mut enc = imbe::encoder::Encoder::new();
    let mut dec = imbe::decoder::Decoder::new();
    let (mut se, mut n) = (0.0f64, 0usize);
    for (i, p) in speech_like(600, 0x5eed).iter().enumerate() {
        let e = enc.encode_params(p);
        assert_eq!(imbe::fec::deinterleave(&e.bits), e.vectors);
        let fr = imbe::fec::decode_frame(&e.bits);
        assert_eq!(fr.info, e.info);
        assert_eq!(fr.error_total(), 0);
        assert_eq!(
            imbe::frame::unpack(e.info),
            imbe::ImbeFrame::Voice(e.fields)
        );
        assert_eq!(
            e.fields.sync(),
            i % 2 == 1,
            "同期ビットは 0 から交互（式 80）"
        );
        let o = dec.decode_bits(&e.bits);
        assert_eq!(o.params.l, e.params.l);
        assert_eq!(o.params.w0, e.params.w0);
        assert_eq!(&o.params.log2_m[..], &e.params.log2_m[..], "フレーム {i}");
        if i >= 2 {
            for idx in 1..=e.params.l {
                let d = e.params.log2_m[idx] - e.target.log2_m[idx];
                se += (d as f64).powi(2);
                n += 1;
            }
        }
    }
    let rms_db = 6.0206 * (se / n as f64).sqrt();
    eprintln!("全速度の量子化の誤差（log2 振幅の RMS）: {rms_db:.2}dB");
    assert!(rms_db < 2.0, "{rms_db}");
}

/// 半速度: 符号ベクトル → 誤り訂正 → 並べ替えの逆で同じ欄に戻り、通しの復号器が符号器の記録したパラメータを再構成する。
/// あわせて量子化の誤差（復号した log2 M̃l − 渡した log2 M̂l の RMS、dB）を測る。
///
/// 測定（2026-11-21、600 フレーム、seed 0x5eed）: RMS 誤差 1.38dB（試験は 2.5dB 未満を求める）。
#[test]
fn halfrate_encoder_vectors_decode_to_the_same_fields() {
    let mut enc = halfrate::encoder::Encoder::new();
    let mut dec = halfrate::decoder::Decoder::new();
    let (mut se, mut n) = (0.0f64, 0usize);
    for (i, p) in speech_like(600, 0x5eed).iter().enumerate() {
        let e = enc.encode_params(p);
        let fr = halfrate::fec::decode(e.vectors);
        assert_eq!(fr.info, e.info);
        assert_eq!(fr.error_total(), 0);
        assert!(!fr.c0_uncorrectable);
        assert_eq!(
            halfrate::frame::unpack(e.info),
            halfrate::HalfRateFrame::Voice(e.fields)
        );
        let o = dec.decode_vectors(e.vectors);
        assert_eq!(o.params.l, e.params.l);
        assert_eq!(o.params.w0, e.params.w0);
        assert_eq!(&o.params.log2_m[..], &e.params.log2_m[..], "フレーム {i}");
        if i >= 2 {
            for idx in 1..=e.params.l {
                let d = e.params.m[idx].log2() - e.target.m[idx].log2();
                se += (d as f64).powi(2);
                n += 1;
            }
        }
    }
    let rms_db = 6.0206 * (se / n as f64).sqrt();
    eprintln!("半速度の量子化の誤差（log2 振幅の RMS）: {rms_db:.2}dB");
    assert!(rms_db < 2.5, "{rms_db}");
}
