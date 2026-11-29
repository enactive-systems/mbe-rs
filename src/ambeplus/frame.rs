//! AMBE+ 4000（RATET 26）の 80 音声ビットの欄とフレームの種類。
//!
//! # 出自
//! ambe2-c の `ambeplus.c`（MIT）の `L4000` の欄の位置・`ambeplus_frame_kind`・`ap_tone` を読んで書いた（PROVENANCE.md 第 2 期 A1）。
//! 位置は直列（優先度）順の音声ビットの番号で、欄の中は MSB が先。
//!
//! | 欄 | ビット | 意味 |
//! |---|---|---|
//! | b0 7 | 0–5, 79 | ピッチ（0–123 音声、124 背景雑音、125・127 消失、126 トーン） |
//! | b1 6 | 50–55 | 6 帯域の有声/無声（MSB が最低域） |
//! | b2 6 | 6–9, 56, 57 | 利得 |
//! | b3 9 | 10–16, 58, 59 | PRBA G2–G4 |
//! | b4 7 | 17–21, 60, 61 | PRBA G5–G8 |
//! | 高次係数 5×4 | 22–25+62, 26–29+63, 30–33+64, 34–37+65 | ブロックごとの高次係数（各 32 個） |
//! | 補間 2 | 38–39 | 前半フレームの補間の重み |
//! | 第 2 層 3+7 | 40–42, 43–49 | 半フレームの利得の項・スペクトルの誤差の DCT 係数の VQ |
//! | 第 2 層の続き 1+4×3 | 66, 67–70, 71–74, 75–78 | 前半フレームのスペクトルの誤差の VQ（足し合わせる） |
//!
//! 保護される 36 ビット = 0–35（b0 の上位 6、b2 の上位 4、b3 の上位 7、b4 の上位 5、高次係数の上位 4×3 と 2）。
//!
//! トーンフレーム（b0 = 126）: 番号 I の上位 3 ビットはビット 6–8 の 3 ビットの値 v を `TONE_TOP[v]` へ並べ替えたもの、
//! 下位 5 ビット t4..t0 はビット 9, 56, 57, 10, 11。振幅 A（8 ビット、MSB が先）はビット 12–16, 58, 59, 17。
//! 有効な番号は 5–122（単音 31.25·I Hz）、128–143（DTMF）、144–147（呼び出し音）。それ以外は消失。

use super::fec::SPEECH_BITS;

/// 欄の位置（直列の音声ビットの番号、MSB が先）。
const B0: [u8; 7] = [0, 1, 2, 3, 4, 5, 79];
const B1: [u8; 6] = [50, 51, 52, 53, 54, 55];
const B2: [u8; 6] = [6, 7, 8, 9, 56, 57];
const B3: [u8; 9] = [10, 11, 12, 13, 14, 15, 16, 58, 59];
const B4: [u8; 7] = [17, 18, 19, 20, 21, 60, 61];
const HOC: [[u8; 5]; 4] = [
    [22, 23, 24, 25, 62],
    [26, 27, 28, 29, 63],
    [30, 31, 32, 33, 64],
    [34, 35, 36, 37, 65],
];
const INTERP: [u8; 2] = [38, 39];
const L2_GAIN: [u8; 3] = [40, 41, 42];
const L2_VQ: [u8; 7] = [43, 44, 45, 46, 47, 48, 49];
const L2X: [[u8; 4]; 3] = [[67, 68, 69, 70], [71, 72, 73, 74], [75, 76, 77, 78]];
const L2X_BIT: u8 = 66;
/// トーン番号の下位 5 ビット（t4..t0）と振幅（MSB が先）。
const TONE_ID: [u8; 5] = [9, 56, 57, 10, 11];
const TONE_AMP: [u8; 8] = [12, 13, 14, 15, 16, 58, 59, 17];
/// ビット 6–8 の値 → トーン番号のビット 7..5。
const TONE_TOP: [u8; 8] = [4, 0, 1, 2, 3, 7, 6, 5];

/// 生の欄（解析用）。どの種類のフレームでも 80 ビットをこの欄に切って読める。
#[derive(Clone, Copy, Debug, PartialEq, Eq, Default)]
pub struct Fields {
    pub b0: u8,
    /// 6 帯域の有声/無声（ビット 5 = 最低域の帯）
    pub b1: u8,
    pub b2: u8,
    pub b3: u16,
    pub b4: u8,
    /// 高次係数の 4 ブロックの番号（各 5 ビット）
    pub hoc: [u8; 4],
    /// 前半フレームの補間（2 ビット）
    pub interp: u8,
    /// 第 2 層の利得の項（3 ビット）
    pub l2_gain: u8,
    /// 第 2 層の DCT 係数の VQ（7 ビット）
    pub l2_vq: u8,
    /// 第 2 層の続き: ビット 67–70・71–74・75–78 の 3 欄（各 4 ビット）
    pub l2x: [u8; 3],
    /// 第 2 層の続き: ビット 66（2 項の VQ）
    pub l2x_bit: u8,
}

/// トーンフレームの欄。
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct ToneFields {
    /// トーン番号 I（AMBE+ の番号。DTMF の並びは AMBE+2 と違う）
    pub index: u8,
    /// 振幅 A（8 ビット）
    pub amplitude: u8,
}

/// フレームの種類。
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Frame {
    /// 音声（b0 = 0–123）
    Voice(Fields),
    /// 背景雑音（b0 = 124）: 音声と同じ欄で、全帯域を無声として復号する（b1 は使わない）
    Noise(Fields),
    /// トーン（b0 = 126、有効な番号）
    Tone(ToneFields),
    /// 消失（b0 = 125・127、または b0 = 126 で規格外の番号）
    Erasure,
}

fn read(s: &[u8; SPEECH_BITS], pos: &[u8]) -> u16 {
    pos.iter()
        .fold(0u16, |v, &p| (v << 1) | u16::from(s[p as usize] & 1))
}

fn write(s: &mut [u8; SPEECH_BITS], pos: &[u8], v: u16) {
    let n = pos.len();
    for (i, &p) in pos.iter().enumerate() {
        s[p as usize] = ((v >> (n - 1 - i)) & 1) as u8;
    }
}

impl Fields {
    /// 80 ビットを欄に切る（種類は見ない）。
    pub fn from_bits(s: &[u8; SPEECH_BITS]) -> Self {
        Self {
            b0: read(s, &B0) as u8,
            b1: read(s, &B1) as u8,
            b2: read(s, &B2) as u8,
            b3: read(s, &B3),
            b4: read(s, &B4) as u8,
            hoc: core::array::from_fn(|k| read(s, &HOC[k]) as u8),
            interp: read(s, &INTERP) as u8,
            l2_gain: read(s, &L2_GAIN) as u8,
            l2_vq: read(s, &L2_VQ) as u8,
            l2x: core::array::from_fn(|k| read(s, &L2X[k]) as u8),
            l2x_bit: s[L2X_BIT as usize] & 1,
        }
    }

    /// 欄 → 80 ビット（幅を超えるビットは捨てる）。
    pub fn to_bits(&self) -> [u8; SPEECH_BITS] {
        let mut s = [0u8; SPEECH_BITS];
        write(&mut s, &B0, self.b0 as u16);
        write(&mut s, &B1, self.b1 as u16);
        write(&mut s, &B2, self.b2 as u16);
        write(&mut s, &B3, self.b3);
        write(&mut s, &B4, self.b4 as u16);
        for (pos, &v) in HOC.iter().zip(self.hoc.iter()) {
            write(&mut s, pos, v as u16);
        }
        write(&mut s, &INTERP, self.interp as u16);
        write(&mut s, &L2_GAIN, self.l2_gain as u16);
        write(&mut s, &L2_VQ, self.l2_vq as u16);
        for (pos, &v) in L2X.iter().zip(self.l2x.iter()) {
            write(&mut s, pos, v as u16);
        }
        s[L2X_BIT as usize] = self.l2x_bit & 1;
        s
    }
}

/// トーン番号と振幅を読む（b0 は見ない）。
pub fn tone_fields(s: &[u8; SPEECH_BITS]) -> ToneFields {
    let top = TONE_TOP[read(s, &[6, 7, 8]) as usize];
    let index = (top << 5) | read(s, &TONE_ID) as u8;
    ToneFields {
        index,
        amplitude: read(s, &TONE_AMP) as u8,
    }
}

/// 規格（チップ）の有効なトーン番号か（5–122・128–147）。
pub fn tone_is_valid(index: u8) -> bool {
    matches!(index, 5..=122 | 128..=147)
}

/// 80 ビット → フレーム。
pub fn unpack(s: &[u8; SPEECH_BITS]) -> Frame {
    let f = Fields::from_bits(s);
    match f.b0 {
        0..=123 => Frame::Voice(f),
        124 => Frame::Noise(f),
        126 => {
            let t = tone_fields(s);
            if tone_is_valid(t.index) {
                Frame::Tone(t)
            } else {
                Frame::Erasure
            }
        }
        _ => Frame::Erasure,
    }
}

/// フレーム → 80 ビット。消失は b0 = 125、ほかの欄は 0。トーンは b0 = 126 と番号・振幅、ほかは 0。
pub fn pack(f: &Frame) -> [u8; SPEECH_BITS] {
    match f {
        Frame::Voice(v) | Frame::Noise(v) => v.to_bits(),
        Frame::Erasure => Fields {
            b0: 125,
            ..Fields::default()
        }
        .to_bits(),
        Frame::Tone(t) => {
            let mut s = Fields {
                b0: 126,
                ..Fields::default()
            }
            .to_bits();
            let top = TONE_TOP
                .iter()
                .position(|&v| v == t.index >> 5)
                .expect("TONE_TOP は 0..8 の並べ替え") as u16;
            write(&mut s, &[6, 7, 8], top);
            write(&mut s, &TONE_ID, (t.index & 0x1f) as u16);
            write(&mut s, &TONE_AMP, t.amplitude as u16);
            s
        }
    }
}
