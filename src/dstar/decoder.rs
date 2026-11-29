//! D-STAR（AMBE 3600x2400）の通しの復号器。
//!
//! 1 フレームの流れ: 72 チャネルビット → `fec`（硬判定・軟判定）→ `frame::unpack` → `params::ParamDecoder::decode`
//! → 強調（BABA §8、`enhance`）→ 適応平滑（BABA §9、`Smoother`）→ 合成（BABA §11、`Synth::synthesize`）。
//! 誤り訂正の無い入口: 直列の 48 ビット [`Decoder::decode_serial`]、RATET 0 の 6 バイト [`Decoder::decode_r0`]、
//! RATET 31（2000 bps）の 5 バイト [`Decoder::decode_r31`]（[`Decoder::new_2000`] の復号器で）。
//!
//! 公開の規格が無いので本実装で決めたこと（PROVENANCE 第 2 期 課題 D）。半速度（BABA-1 §5.5〜5.7）の規則を、
//! 同じ形の誤り訂正（拡張 Golay の ĉ0 と、PN を掛けた ĉ1）にそのまま当てる:
//! - ε_T = ε0 + ε1、ε_R(0) = 0.95 ε_R(−1) + [`ER_GAIN`]·ε_T（BABA-1 式 56 の係数 0.001064 = 0.05/47 の 47 を、
//!   この符号の保護ビット 48 に替えた 0.05/48）。
//! - 無効（繰り返し）= 硬判定では ĉ0 か ĉ1 の訂正不能（4 誤りの検出）または §5.6 の [`RepeatRule::STANDARD`]、
//!   軟判定では [`RepeatRule::SOFT`]（半速度と同じ閾値。軟判定の ε は硬判定より大きく出る）。D-STAR の符号でも BPSK・AWGN で
//!   確かめた（`examples/dstar_fec_rules.rs`。Eb/N0 2dB で 正しく通る/誤って通る/正しいのに捨てる が 硬判定 + 規格 79.6/1.97/4.4%、
//!   軟 + 規格 83.4/0.51/15.0%、軟 + SOFT 96.7/0.86/1.7%。実チップのフレームの音声ビットでも同じ。D-STAR の受信の軟値は手元に無い）。
//!   半速度の ĉ1 は Golay(23,12) で 4 誤りを検出できないが、ここは拡張 Golay なので ĉ1 の訂正不能も使う（本実装の選択）。
//!   加えて消失（b0 = 125・127、規格外のトーン）と伝送路で失われたフレーム（[`Decoder::decode_lost`]）。
//! - 消音 = ε_R > 0.096 または無効が 4 枚続いた（4 回目の繰り返しの代わり）。ambe2-c の注記「the engine repeats the last frame
//!   three times, then mutes, as the chip」とも合う。消音は [−5, 5] の一様な雑音で、合成器を初期値へ戻す。
//! - 繰り返しは前の有効なフレームで合成に使った値（強調・平滑の後）をそのまま合成し、予測の記憶は変えない。
//! - 背景雑音（b0 = 124）は全帯域を無声にした音声として復号し、予測の記憶も更新する（ambe2-c と同じ）。
//! - トーン: AMBE-2000 の形は AMBE+ の番号を AMBE+2 の番号へ写し（`ambeplus::decoder::to_ambe2_tone`、振幅は実チップの
//!   −86.8 dBFS + 0.354·A）、AMBE-1000 の DTMF は各成分 −32.5 + 24·A/256 dBFS（`ambeplus.c` の注記の実チップの値）を
//!   `tone` の AD（単音の RMS −3.01 + 0.711·(AD − 127) dBFS）の最も近い段へ丸めて `ToneSynth` で作り、丸めた分を
//!   [`tone_level_gain`] の倍率で戻す（成分の RMS が実チップの式どおりになる）。周波数は表 9 の値をそのまま使う
//!   （ambe-plus は DTMF を最大 ±7Hz ずらして出すが、合わせない。PROVENANCE 第 3 期 課題 M）。

use crate::ambeplus::decoder::to_ambe2_tone;
use crate::ambeplus::frame::ToneFields as ApTone;
use crate::enhance::{Smoother, enhance};
use crate::halfrate::ToneFields as Ambe2Tone;
pub use crate::halfrate::decoder::RepeatRule;
use crate::synth::{Synth, to_pcm};
use crate::tone::ToneSynth;
use crate::types::{FRAME_SAMPLES, MbeParams, ParamKind};

use super::fec::{self, CHANNEL_BITS, CHANNEL_BYTES, FecResult, SPEECH_BITS};
use super::frame::{Fields, Frame, ToneFields, ToneFormat, unpack};
use super::params::{ParamConfig, ParamDecoder};

/// ε_R の減衰（BABA-1 式 56）。
const ER_DECAY: f32 = 0.95;
/// ε_R の ε_T の係数（0.05/48。モジュールの doc）。
pub const ER_GAIN: f32 = 0.05 / 48.0;
/// ε_R がこれを超えたら消音（BABA-1 §5.7）。
const ER_MUTE: f32 = 0.096;
/// 無効なフレームがこの枚数続いたら（4 回目の繰り返しの代わりに）消音。
pub const MUTE_AFTER_INVALID: u32 = 4;
const COMFORT_NOISE: f32 = 5.0;
const NOISE_SEED: u32 = 0x2545_f491;

/// フレームの扱い。
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum FrameAction {
    Normal,
    Repeat,
    Mute,
}

/// 1 フレームの復号結果。
#[derive(Clone, Debug)]
pub struct Output {
    pub pcm: [i16; FRAME_SAMPLES],
    /// 受信したフレームの種類（失われたフレームは `Erasure`）
    pub frame: Frame,
    /// 48 ビットを欄に切った値（種類を問わない。失われたフレームは全 0）
    pub fields: Fields,
    /// 誤り訂正の結果（誤り訂正の無い入口と失われたフレームは `None`）
    pub fec: Option<FecResult>,
    /// 音声・背景雑音のフレームで復号したパラメータ（強調の前）
    pub params: Option<MbeParams>,
    /// 合成に使った値（強調・平滑の後）。トーンは無音フレームの値に `ParamKind::Tone` を付けたもの
    pub synthesized: MbeParams,
    pub action: FrameAction,
    /// 誤り率の推定 ε_R
    pub e_r: f32,
}

#[allow(clippy::large_enum_variant)]
#[derive(Clone, Debug)]
enum Last {
    Mbe(MbeParams),
    /// トーンの番号と AD、AD の段の丸めを戻す倍率（[`tone_level_gain`]）
    Tone(Ambe2Tone, f32),
}

/// D-STAR の復号器。
#[derive(Clone, Debug)]
pub struct Decoder {
    cfg: ParamConfig,
    tone_format: ToneFormat,
    hard_rule: RepeatRule,
    soft_rule: RepeatRule,
    params: ParamDecoder,
    smoother: Smoother,
    synth: Synth,
    tone: ToneSynth,
    last: Last,
    e_r: f32,
    invalid_run: u32,
    noise: u32,
}

impl Default for Decoder {
    fn default() -> Self {
        Self::new()
    }
}

impl Decoder {
    /// 既定（2400 bps、チップの則、差分の利得、AMBE-1000 のトーン）。
    pub fn new() -> Self {
        Self::with_config(ParamConfig::default(), ToneFormat::default())
    }

    /// 2000 bps（RATET 31。AMBE-2000 の形のトーン）の復号器。
    pub fn new_2000() -> Self {
        Self::with_config(
            ParamConfig {
                rate: super::frame::Rate::R2000,
                ..ParamConfig::default()
            },
            ToneFormat::Ambe2000,
        )
    }

    /// パラメータの設定とトーンの形を指定して作る。
    pub fn with_config(cfg: ParamConfig, tone_format: ToneFormat) -> Self {
        Self {
            cfg,
            tone_format,
            hard_rule: RepeatRule::STANDARD,
            soft_rule: RepeatRule::SOFT,
            params: ParamDecoder::new(cfg),
            smoother: Smoother::new(),
            synth: Synth::new(),
            tone: ToneSynth::new(),
            last: Last::Mbe(MbeParams::silence()),
            e_r: 0.0,
            invalid_run: 0,
            noise: NOISE_SEED,
        }
    }

    /// 繰り返しの規則を替える（既定は硬判定 `STANDARD`・軟判定 `SOFT`）。
    pub fn set_rules(&mut self, hard: RepeatRule, soft: RepeatRule) {
        self.hard_rule = hard;
        self.soft_rule = soft;
    }

    /// 初期状態へ戻す（設定と規則は保つ）。
    pub fn reset(&mut self) {
        let (h, s) = (self.hard_rule, self.soft_rule);
        *self = Self::with_config(self.cfg, self.tone_format);
        self.set_rules(h, s);
    }

    /// 9 バイト（D-STAR の空中の順、バイトの LSB が先）の硬判定。
    pub fn decode_bytes(&mut self, frame: &[u8; CHANNEL_BYTES]) -> Output {
        self.decode_fec(fec::decode_bytes(frame))
    }

    /// 72 チャネルビット（0/1）の硬判定。
    pub fn decode_bits(&mut self, ch: &[u8; CHANNEL_BITS]) -> Output {
        self.decode_fec(fec::decode(ch))
    }

    /// 72 個の LLR（空中のビットの順、正 = 1）の軟判定。
    pub fn decode_soft(&mut self, llr: &[f32; CHANNEL_BITS]) -> Output {
        self.decode_fec(fec::decode_soft(llr))
    }

    /// 誤り訂正の後の結果から。
    pub fn decode_fec(&mut self, f: FecResult) -> Output {
        let e_t = f.error_total();
        self.e_r = ER_DECAY * self.e_r + ER_GAIN * e_t as f32;
        let fec_bad = if f.soft {
            self.soft_rule.rejects(f.errors[0], e_t)
        } else {
            f.uncorrectable[0] || f.uncorrectable[1] || self.hard_rule.rejects(f.errors[0], e_t)
        };
        let frame = unpack(&f.speech, self.cfg.rate, self.tone_format);
        let fields = Fields::from_bits(&f.speech);
        self.finish(frame, fields, Some(f), fec_bad, e_t)
    }

    /// 誤り訂正の無い 48 音声ビット（RATET 0、または 2000 bps を 2400 bps の並びへ広げたもの）。ε は 0 として扱う。
    pub fn decode_serial(&mut self, s: &[u8; SPEECH_BITS]) -> Output {
        self.e_r *= ER_DECAY;
        let frame = unpack(s, self.cfg.rate, self.tone_format);
        self.finish(frame, Fields::from_bits(s), None, false, 0)
    }

    /// RATET 0（2400 bps、FEC なし）の 6 バイトのチャネルフレーム。
    pub fn decode_r0(&mut self, frame: &[u8; 6]) -> Output {
        self.decode_serial(&super::frame::serial_from_r0(frame))
    }

    /// RATET 31（2000 bps、FEC なし）の 5 バイトのチャネルフレーム。復号器は [`Decoder::new_2000`] で作ったもの
    /// （`ParamConfig::rate` が `Rate::R2000`）を使う。
    pub fn decode_r31(&mut self, frame: &[u8; 5]) -> Output {
        debug_assert_eq!(
            self.cfg.rate,
            super::frame::Rate::R2000,
            "2000 bps の復号器で呼ぶ"
        );
        let t = super::frame::serial_from_r31(frame);
        self.decode_serial(&super::frame::spread_2000(&t))
    }

    /// 伝送路で失われたフレーム（ε_R は変えない）。
    pub fn decode_lost(&mut self) -> Output {
        self.invalid_run = self.invalid_run.saturating_add(1);
        let action = self.action_for_invalid();
        let (pcm, synthesized) = self.invalid(action);
        Output {
            pcm,
            frame: Frame::Erasure,
            fields: Fields::default(),
            fec: None,
            params: None,
            synthesized,
            action,
            e_r: self.e_r,
        }
    }

    fn action_for_invalid(&self) -> FrameAction {
        if self.e_r > ER_MUTE || self.invalid_run >= MUTE_AFTER_INVALID {
            FrameAction::Mute
        } else {
            FrameAction::Repeat
        }
    }

    fn finish(
        &mut self,
        frame: Frame,
        fields: Fields,
        fec: Option<FecResult>,
        fec_bad: bool,
        e_t: u32,
    ) -> Output {
        // トーンは合成を 1 回だけ呼んで有効性も決める（写した先が AMBE+2 の表に無ければ消失）
        let mut tone_pcm = None;
        let mut tone_a2 = None;
        let mut tone_gain = 1.0f32;
        let invalid = fec_bad
            || match frame {
                Frame::Erasure => true,
                Frame::Tone(t) if !fec_bad && self.e_r <= ER_MUTE => {
                    let a2 = to_ambe2(&t);
                    tone_gain = tone_level_gain(&t);
                    tone_pcm = self.tone.synthesize(&a2);
                    tone_a2 = Some(a2);
                    tone_pcm.is_none()
                }
                _ => false,
            };
        if invalid {
            self.invalid_run = self.invalid_run.saturating_add(1);
        } else {
            self.invalid_run = 0;
        }
        let action = if self.e_r > ER_MUTE || self.invalid_run >= MUTE_AFTER_INVALID {
            FrameAction::Mute
        } else if invalid {
            FrameAction::Repeat
        } else {
            FrameAction::Normal
        };
        let mut params = None;
        let (pcm, synthesized) = match action {
            FrameAction::Normal => match frame {
                Frame::Voice(v) | Frame::Noise(v) => {
                    let raw = self.params.decode(&v, matches!(frame, Frame::Noise(_)));
                    let mut p = raw.clone();
                    enhance(&mut p);
                    self.smoother.apply(&mut p, self.e_r, e_t);
                    let pcm = to_pcm(&self.synth.synthesize(&p));
                    self.last = Last::Mbe(p.clone());
                    params = Some(raw);
                    (pcm, p)
                }
                Frame::Tone(t) => {
                    let x = scaled(tone_pcm.expect("有効なトーンは合成済み"), tone_gain);
                    self.last = Last::Tone(tone_a2.expect("有効なトーンは写し済み"), tone_gain);
                    self.synth.reset();
                    (to_pcm(&x), tone_params(&t))
                }
                Frame::Erasure => unreachable!("消失は無効"),
            },
            a => self.invalid(a),
        };
        Output {
            pcm,
            frame,
            fields,
            fec,
            params,
            synthesized,
            action,
            e_r: self.e_r,
        }
    }

    fn invalid(&mut self, action: FrameAction) -> ([i16; FRAME_SAMPLES], MbeParams) {
        match action {
            FrameAction::Mute => self.mute(),
            _ => self.repeat(),
        }
    }

    fn repeat(&mut self) -> ([i16; FRAME_SAMPLES], MbeParams) {
        match self.last.clone() {
            Last::Mbe(p) => (to_pcm(&self.synth.synthesize(&p)), p),
            Last::Tone(t, g) => {
                let x = scaled(self.tone.synthesize(&t).expect("保存したトーンは有効"), g);
                self.synth.reset();
                let mut p = MbeParams::silence();
                p.kind = ParamKind::Tone {
                    index: t.index,
                    amplitude: t.amplitude,
                };
                (to_pcm(&x), p)
            }
        }
    }

    fn mute(&mut self) -> ([i16; FRAME_SAMPLES], MbeParams) {
        let p = match &self.last {
            Last::Mbe(p) => p.clone(),
            Last::Tone(..) => MbeParams::silence(),
        };
        self.synth.reset();
        let mut x = [0.0f32; FRAME_SAMPLES];
        for v in x.iter_mut() {
            let mut s = self.noise;
            s ^= s << 13;
            s ^= s >> 17;
            s ^= s << 5;
            self.noise = s;
            *v = COMFORT_NOISE * (2.0 * (s as f32 / u32::MAX as f32) - 1.0);
        }
        (to_pcm(&x), p)
    }
}

/// AMBE+ の DTMF の番号 128 + (4·列 + 行) の基点。
const DTMF_BASE: u8 = 128;

/// D-STAR のトーンの欄 → AMBE+2 の番号と振幅 AD（`tone` が合成する形）。
pub fn to_ambe2(t: &ToneFields) -> Ambe2Tone {
    match *t {
        ToneFields::Ambe2000 { index, amplitude } => to_ambe2_tone(&ApTone { index, amplitude }),
        ToneFields::Dtmf {
            column,
            row,
            amplitude,
        } => {
            // 番号は AMBE+ の DTMF の並び（128 + 4·列 + 行）を AMBE+2 へ写す
            let index = to_ambe2_tone(&ApTone {
                index: DTMF_BASE + 4 * (column & 3) + (row & 3),
                amplitude: 0,
            })
            .index;
            // 各成分の RMS [dBFS] = −32.5 + 24·A/256（`ambeplus.c` の注記の実チップの値）
            let level = -32.5 + 24.0 * amplitude as f32 / 256.0;
            let ad = (127.0 + (level + 3.0103) / 0.711).round().clamp(0.0, 127.0) as u8;
            Ambe2Tone {
                index,
                amplitude: ad,
            }
        }
    }
}

/// 成分の RMS [dBFS]（実チップの値）。AMBE-2000 の形は単音の値（2 周波数は成分ごとに同じ値）。
pub fn tone_level_db(t: &ToneFields) -> f32 {
    match *t {
        ToneFields::Ambe2000 { amplitude, .. } => -86.8 + 0.354 * amplitude as f32,
        ToneFields::Dtmf { amplitude, .. } => -32.5 + 24.0 * amplitude as f32 / 256.0,
    }
}

/// `tone` の AD の段（0.711dB）へ丸めた分を戻す倍率: 10^((成分の RMS − AD の RMS)/20)。
///
/// `ToneSynth` の成分の RMS は −3.01 + 0.711·(AD − 127) dBFS。これを掛けると成分の RMS が [`tone_level_db`] にちょうど一致する
/// （AD が 127 で頭打ちになる大きな振幅では 16 bit を越え、`to_pcm` で飽和する。ambe-plus の 2400 系の入口も同じ振幅で飽和する。
/// PROVENANCE 第 3 期 課題 M）。
pub fn tone_level_gain(t: &ToneFields) -> f32 {
    let ad = to_ambe2(t).amplitude as f32;
    let ad_db = -3.0103 + 0.711 * (ad - 127.0);
    10f32.powf((tone_level_db(t) - ad_db) / 20.0)
}

fn scaled(mut x: [f32; FRAME_SAMPLES], g: f32) -> [f32; FRAME_SAMPLES] {
    for v in x.iter_mut() {
        *v *= g;
    }
    x
}

fn tone_params(t: &ToneFields) -> MbeParams {
    let a2 = to_ambe2(t);
    let mut p = MbeParams::silence();
    p.kind = ParamKind::Tone {
        index: a2.index,
        amplitude: a2.amplitude,
    };
    p
}
