//! AMBE+ 4000（RATET 26）の通しの復号器（課題 A1・A2）。
//!
//! 1 フレームの流れ: 128 チャネルビット → `fec`（硬判定・軟判定）→ `frame::unpack` → `params::ParamDecoder::decode`
//! → 前半・後半フレームそれぞれに強調（BABA §8、`enhance`）→ 半フレームの合成（BABA §11 を歩み 80 へ一般化、
//! `Synth::synthesize_halves`）。サンプル 0..80 は前のフレームの後半から今の前半へ、80..160 は今の前半から後半へ移る。
//!
//! 規格が無いので本実装で決めたこと（PROVENANCE.md 第 2 期 A1・A2）:
//! - 無効なフレーム = 誤り訂正の訂正数 > [`MAX_CORRECTED`]（3。`crates/t79` の `decode4000` の dist > 3 を失われたフレームとする扱いと同じ）、
//!   消失（b0 = 125・127、規格外の番号のトーン）、伝送路で失われたフレーム（[`Decoder::decode_lost`]）。
//! - 無効なフレームは前の有効なフレームで合成に使った値（強調の後）をそのまま合成する（繰り返し、BABA-1 §5.6 と同じ考え方）。
//!   予測の記憶と利得の記憶は変えない。繰り返しは前のフレームの後半の値を前半・後半の両方に置く（ambe-plus との比較で決めた。`repeat` の doc）。
//!   無効が [`MUTE_AFTER_INVALID`] 枚続いたら（4 回目から）消音
//!   （`ambeplus.c` の注記「the engine repeats the last frame three times, then mutes, as the chip」と BABA-1 §5.7 の 4 枚目と同じ）。
//!   消音は半速度と同じく [−5, 5] の一様な雑音（BABA-1 §5.7）で、合成器を初期値へ戻す。最初の消音のフレームだけは
//!   後半で 0 へ落とす（前半 = 繰り返しの値、後半 = 振幅 0）。ambe-plus の `decode_r26_erased` を外から測ると
//!   3 枚はほぼ同じ大きさ（+0.2〜+0.4dB）、4 枚目 −3.2dB、5 枚目 −28.7dB、6 枚目から無音で、同じ形になる。
//! - 強調（BABA §8）は前半・後半それぞれの値に掛ける（強調は 1 組の振幅だけで決まり、記憶を持たない）。
//! - 背景雑音（b0 = 124）は全帯域を無声にした音声として復号し、予測の記憶も更新する（`ambeplus.c` と同じ）。
//! - 適応平滑（BABA §9）は掛けない: ε_R・ε_T は半速度・全速度の誤り訂正の量で、この符号に当たる定めが無い。
//! - トーン: AMBE+ の番号を AMBE+2 の番号へ写し（DTMF は `ambeplus.c` の `AP_DTMF` の並べ替え、呼び出し音 144–147 は 160–163）、
//!   振幅 A は `ambeplus.c` の注記の実チップの値（単音の RMS が A = 0 で −86.8dBFS、1 段 0.354dB）から AMBE+2 の振幅 AD
//!   （`tone` の 1 段 0.711dB、AD = 127 で単音の RMS −3.01dBFS）の最も近い段へ丸めて `ToneSynth` で作る（0.711dB 刻みになる）。

use crate::enhance::enhance;
use crate::halfrate::ToneFields as Ambe2Tone;
use crate::synth::{Synth, to_pcm};
use crate::tone::ToneSynth;
use crate::types::{FRAME_SAMPLES, MbeParams, ParamKind};

use super::fec::{self, CHANNEL_BITS, FecOutput};
use super::frame::{Fields, Frame, ToneFields, unpack};
use super::params::{FrameParams, GainMode, ParamDecoder};

/// これを超える訂正数のフレームは無効（失われたフレームと同じ）。
pub const MAX_CORRECTED: u32 = 3;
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
    /// 80 ビットを欄に切った値（種類を問わない。失われたフレームは全 0）
    pub fields: Fields,
    /// 誤り訂正の結果（失われたフレームは `None`）
    pub fec: Option<FecOutput>,
    /// 音声・背景雑音のフレームで復号したパラメータ（補正つき、強調の前）
    pub params: Option<FrameParams>,
    /// 合成に使った値（強調の後）: [前半, 後半]。トーンは無音フレームの値に `ParamKind::Tone` を付けたもの（2 つとも）
    pub synthesized: HalfParams,
    pub action: FrameAction,
}

#[allow(clippy::large_enum_variant)]
#[derive(Clone, Debug)]
enum Last {
    Mbe(HalfParams),
    Tone(Ambe2Tone),
}

/// 1 フレームの合成に使った値（強調の後）: 前半・後半フレーム。
pub type HalfParams = [MbeParams; 2];

/// AMBE+ 4000 の復号器。
///
/// 利得の読みは [`GainMode`] で選ぶ。既定（[`Decoder::default`]）は [`GainMode::Absolute`]
/// （T79 の実通話で ambe-plus との比べ合わせのどの指標でも差分より良く、利用者の聞き比べでも採った読み。
/// `crates/t79`・`t61-server` の T79 経路はこれを使う。PROVENANCE.md 第 2 期 A2）。
#[derive(Clone, Debug)]
pub struct Decoder {
    params: ParamDecoder,
    synth: Synth,
    tone: ToneSynth,
    last: Last,
    invalid_run: u32,
    noise: u32,
}

impl Default for Decoder {
    /// [`GainMode::Absolute`] の復号器。
    fn default() -> Self {
        Self::new(GainMode::default())
    }
}

impl Decoder {
    pub fn new(mode: GainMode) -> Self {
        Self {
            params: ParamDecoder::new(mode),
            synth: Synth::new(),
            tone: ToneSynth::new(),
            last: Last::Mbe([MbeParams::silence(), MbeParams::silence()]),
            invalid_run: 0,
            noise: NOISE_SEED,
        }
    }

    pub fn reset(&mut self) {
        *self = Self::new(self.params.mode());
    }

    /// 利得の読み。
    pub fn gain_mode(&self) -> GainMode {
        self.params.mode()
    }

    /// 16 バイト（MSB 先頭。`crates/ambe-plus` の `decode_r26` と同じ並び）の硬判定。
    pub fn decode_bytes(&mut self, frame: &[u8; 16]) -> Output {
        self.decode_bits(&fec::bits_from_bytes(frame))
    }

    /// 128 チャネルビット（0/1）の硬判定。
    pub fn decode_bits(&mut self, ch: &[u8; CHANNEL_BITS]) -> Output {
        let f = fec::decode(ch);
        self.decode_speech(f)
    }

    /// 128 個の LLR（正 = 1）の軟判定。
    pub fn decode_soft(&mut self, llr: &[f32; CHANNEL_BITS]) -> Output {
        let f = fec::decode_soft(llr);
        self.decode_speech(f)
    }

    /// 誤り訂正の後の結果から。
    pub fn decode_speech(&mut self, f: FecOutput) -> Output {
        let frame = unpack(&f.speech);
        let fields = Fields::from_bits(&f.speech);
        let invalid = !is_valid_frame(&f, &frame);
        self.finish(frame, fields, Some(f), invalid)
    }

    /// 伝送路で失われたフレーム。
    pub fn decode_lost(&mut self) -> Output {
        self.finish(Frame::Erasure, Fields::default(), None, true)
    }

    fn finish(
        &mut self,
        frame: Frame,
        fields: Fields,
        fec: Option<FecOutput>,
        invalid: bool,
    ) -> Output {
        if invalid {
            self.invalid_run = self.invalid_run.saturating_add(1);
        } else {
            self.invalid_run = 0;
        }
        let action = if self.invalid_run >= MUTE_AFTER_INVALID {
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
                    let fp = self.params.decode(&v, matches!(frame, Frame::Noise(_)));
                    let mut h = [fp.first_half.clone(), fp.second_half.clone()];
                    for p in h.iter_mut() {
                        enhance(p);
                    }
                    let pcm = to_pcm(&self.synth.synthesize_halves(&h[0], &h[1]));
                    self.last = Last::Mbe(h.clone());
                    params = Some(fp);
                    (pcm, h)
                }
                Frame::Tone(t) => {
                    let a2 = to_ambe2_tone(&t);
                    match self.tone.synthesize(&a2) {
                        Some(x) => {
                            self.last = Last::Tone(a2);
                            self.synth.reset();
                            let tp = tone_params(&t);
                            (to_pcm(&x), [tp.clone(), tp])
                        }
                        // 写した先の番号が AMBE+2 の表に無い（起きないはず）ときは消失と同じ
                        None => self.repeat(),
                    }
                }
                Frame::Erasure => unreachable!("消失は無効"),
            },
            FrameAction::Repeat => self.repeat(),
            FrameAction::Mute => self.mute(),
        };
        Output {
            pcm,
            frame,
            fields,
            fec,
            params,
            synthesized,
            action,
        }
    }

    /// 前の有効なフレームの後半の値を前半・後半の両方に置いて合成する。
    /// 前半・後半の値をそのまま使う読みと、T79 のトレースの繰り返しのフレーム（45 枚・183 枚）で ambe-plus の `decode_r26_erased` と比べて決めた
    /// （PROVENANCE.md 第 2 期 A2）: 音量の相関 後半だけ 0.974 / 0.989、そのまま 0.938 / 0.963、LSD 6.74 / 5.43 対 7.39 / 7.20dB。
    /// ⚠前半だけに入る補正（補間・第 2 層の前半の利得・続き）は繰り返しでは抜ける（同じフレームが続いたときより小さくなりうる）。
    fn repeat(&mut self) -> ([i16; FRAME_SAMPLES], HalfParams) {
        match self.last.clone() {
            Last::Mbe([_, p]) => (
                to_pcm(&self.synth.synthesize_halves(&p, &p)),
                [p.clone(), p],
            ),
            Last::Tone(t) => {
                let x = self.tone.synthesize(&t).expect("保存したトーンは有効");
                self.synth.reset();
                let mut p = MbeParams::silence();
                p.kind = ParamKind::Tone {
                    index: t.index,
                    amplitude: t.amplitude,
                };
                (to_pcm(&x), [p.clone(), p])
            }
        }
    }

    /// 消音。最初の消音のフレーム（無効の 4 枚目）は、前半を繰り返しの値、後半を同じ ω0・L で振幅 0 の値にして合成し
    /// （サンプル 80..160 で 0 へ落ちる）、それに快適雑音を足す。2 枚目からは合成器を初期値へ戻して快適雑音だけ。
    /// ambe-plus の `decode_r26_erased` を外から測った動き（3 枚はほぼ同じ大きさ、4 枚目 −3.2dB、5 枚目 −28.7dB、以後は無音。
    /// PROVENANCE.md 第 2 期 A2）に、段差なく揃えるため（本実装の選択）。
    fn mute(&mut self) -> ([i16; FRAME_SAMPLES], HalfParams) {
        let mut x = [0.0f32; FRAME_SAMPLES];
        let p = match &self.last {
            Last::Mbe([_, p]) if self.invalid_run == MUTE_AFTER_INVALID => {
                let mut zero = p.clone();
                zero.m = [0.0; crate::types::MAX_L + 1];
                x = self.synth.synthesize_halves(p, &zero);
                [p.clone(), zero]
            }
            Last::Mbe(h) => h.clone(),
            Last::Tone(_) => [MbeParams::silence(), MbeParams::silence()],
        };
        self.synth.reset();
        for v in x.iter_mut() {
            let mut s = self.noise;
            s ^= s << 13;
            s ^= s >> 17;
            s ^= s << 5;
            self.noise = s;
            *v += COMFORT_NOISE * (2.0 * (s as f32 / u32::MAX as f32) - 1.0);
        }
        (to_pcm(&x), p)
    }
}

/// 誤り訂正の結果がこの復号器で有効なフレームか（訂正数 ≤ [`MAX_CORRECTED`] かつ消失でない）。
/// 偽のフレームを [`Decoder::decode_speech`] などへ渡すと繰り返し・消音になる。
/// 呼び出し側が統計（妥当なフレームの数など）を復号器と同じ規則で数えるためのもの。
pub fn is_valid(f: &FecOutput) -> bool {
    is_valid_frame(f, &unpack(&f.speech))
}

fn is_valid_frame(f: &FecOutput, frame: &Frame) -> bool {
    f.corrected <= MAX_CORRECTED && !matches!(frame, Frame::Erasure)
}

/// AMBE+ の DTMF の番号 128 + (4·列 + 行)（1 4 7 * 2 5 8 0 3 6 9 # A B C D）→ AMBE+2 の番号（`ambeplus.c` の `AP_DTMF`）。
const AP_DTMF: [u8; 16] = [
    129, 132, 135, 142, 130, 133, 136, 128, 131, 134, 137, 143, 138, 139, 140, 141,
];

/// AMBE+ のトーン → AMBE+2 の番号と振幅 AD（7 ビット）。
pub fn to_ambe2_tone(t: &ToneFields) -> Ambe2Tone {
    let index = match t.index {
        128..=143 => AP_DTMF[(t.index - 128) as usize],
        144..=147 => t.index + 16,
        i => i,
    };
    // 単音の RMS [dBFS]: A = 0 で −86.8、1 段 0.354dB（ambeplus.c の注記の実チップの値）
    let level = -86.8 + 0.354 * t.amplitude as f32;
    // tone の AD: 単音のピーク 2M、M = 16384·10^(0.03555(AD − 127)) ⟹ RMS = −3.01 + 0.711 (AD − 127) [dBFS]
    let ad = (127.0 + (level + 3.0103) / 0.711).round().clamp(0.0, 127.0) as u8;
    Ambe2Tone {
        index,
        amplitude: ad,
    }
}

fn tone_params(t: &ToneFields) -> MbeParams {
    let mut p = MbeParams::silence();
    p.kind = ParamKind::Tone {
        index: t.index,
        amplitude: t.amplitude,
    };
    p
}
