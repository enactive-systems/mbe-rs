//! 2400 bps の 48 音声ビットの欄とフレームの種類（D-STAR / AMBE-3000R の RATET 0・22）と、2000 bps（RATET 31）の読み。
//!
//! # 出自
//! ambe2-c の `ambeplus.c`（MIT）の `L2400`・`L2000` の欄の位置、`ambeplus_frame_kind`、`ap_tone` を読んで書いた
//! （PROVENANCE 第 2 期 課題 D）。位置は直列（優先度）順の音声ビットの番号で、欄の中は MSB が先。
//! mbelib（ISC）の `mbe_decodeAmbe2400Parms` の欄の位置（49 ビットの `ambe_d`、24 番を飛ばす）とも一致する
//! （`ambe_d` の番号 i ≥ 25 が直列の i − 1）。
//!
//! | 欄 | ビット | 意味 |
//! |---|---|---|
//! | b0 7 | 0–5, 47 | ピッチ（0–123 音声、124 背景雑音、125・127 消失、126 トーン） |
//! | b1 4 | 37–40 | 有声/無声の番号（`tables::dstar::VUV` の 16 通り） |
//! | b2 6 | 6–9, 41, 42 | 利得 |
//! | b3 9 | 10–16, 43, 44 | PRBA G2–G4 |
//! | b4 7 | 17–21, 45, 46 | PRBA G5–G8 |
//! | b5 4 | 22–25 | 高次係数 1 |
//! | b6 4 | 26–29 | 高次係数 2 |
//! | b7 4 | 30–33 | 高次係数 3 |
//! | b8 3 | 34–36 | 高次係数 4 の**上位 3 ビット**（16 個の表の偶数の番号 = b8·2。mbelib の `b8 = bits << 1`） |
//!
//! トーン（b0 = 126）の 2 つの形（`ap_tone`）:
//! - [`ToneFormat::Ambe2000`]（RATET 22・31 などの AMBE-2000 の形）: 番号 I の上位 3 ビット = ビット 6–8 の値 v の `TONE_TOP[v]`、
//!   下位 5 ビット = ビット 9, 41, 42, 10, 11。振幅 A = ビット 12–16, 43, 44, 17（MSB が先）。有効 = 5–122・128–147。
//! - [`ToneFormat::Ambe1000Dtmf`]（RATET 0 = AMBE-1000 の形）: 必ず DTMF。列 = ビット 6–7、行 = ビット 8–9、
//!   振幅 A = ビット 10–17（各成分 −32.5 + 24·A/256 dBFS）。
//!
//! 2000 bps（RATET 31）: 2400 bps の欄から LSB を落とした 40 ビット（b1 は全部）。ambe2-c は 40 ビットを 2400 bps の並びへ
//! 広げてから（落とした LSB = 0）同じ欄で読み、ピッチと利得を 2 つの 2400 bps の値の中間で読む（`params`）。
//! トーンの番号と振幅は広げた並びの別の位置（番号の下位 5 ビット = 9, 41, 10, 11, 12、振幅 = 13–16, 43, 17–19）。
//! 40 ビットから 48 ビットへの広げ方（[`spread_2000`]）は ambe2-c の `blip25.c`（読まない）にあるので、`crates/ambe-plus` の
//! `blip25_decode_ambeplus_r31` を（ヘッダの宣言だけ見て）ブラックボックスとして呼び、入出力から決めた（`examples/dstar_r31_probe.rs`、
//! PROVENANCE 第 2 期 課題 D）: 40 ビットは 48 ビットの並びの、落とした 8 個の LSB の位置を除いた位置へ順に入る。
//!
//! FEC の無い速度のチャネルフレーム（RATET 0 = 6 バイト、RATET 31 = 5 バイト）: `ambeplus_fec.c` の注記「FEC-less rates use the same
//! interleaver on s」のとおり、直列の音声ビットを 12 行へ列ごとに書き（先頭 N % 12 行が 1 長い）行ごとに読み、MSB が先のバイトにする
//! （[`interleave_positions`]）。RATET 0 は ambe-plus の `blip25_decode_ambeplus_r0` と `blip25_decode_ambeplus2400` の PCM が 50 列中 50 列で
//! 一致することで、RATET 31 は上の広げ方の照合（インタリーブ無しでは 0/40）で確かめた。

use super::fec::SPEECH_BITS;

/// 欄の位置（直列の音声ビットの番号、MSB が先）。
const B0: [u8; 7] = [0, 1, 2, 3, 4, 5, 47];
const B1: [u8; 4] = [37, 38, 39, 40];
const B2: [u8; 6] = [6, 7, 8, 9, 41, 42];
const B3: [u8; 9] = [10, 11, 12, 13, 14, 15, 16, 43, 44];
const B4: [u8; 7] = [17, 18, 19, 20, 21, 45, 46];
const B5: [u8; 4] = [22, 23, 24, 25];
const B6: [u8; 4] = [26, 27, 28, 29];
const B7: [u8; 4] = [30, 31, 32, 33];
const B8: [u8; 3] = [34, 35, 36];
/// 2400 bps の AMBE-2000 のトーンの番号の下位 5 ビット（t4..t0）と振幅（MSB が先）。
const TONE_ID: [u8; 5] = [9, 41, 42, 10, 11];
const TONE_AMP: [u8; 8] = [12, 13, 14, 15, 16, 43, 44, 17];
/// 2000 bps（広げた並び）のトーンの番号の下位 5 ビットと振幅。
const TONE_ID_2000: [u8; 5] = [9, 41, 10, 11, 12];
const TONE_AMP_2000: [u8; 8] = [13, 14, 15, 16, 43, 17, 18, 19];
/// ビット 6–8 の値 → トーン番号のビット 7..5（`ap_tone` の `DEF`）。
const TONE_TOP: [u8; 8] = [4, 0, 1, 2, 3, 7, 6, 5];
/// 2000 bps で落とす LSB の位置（b0, b2, b3, b4, b5, b6, b7, b8 の LSB）。
pub const DROPPED_2000: [u8; 8] = [47, 42, 44, 46, 25, 29, 33, 36];

/// 速度（欄の読み方）。
#[derive(Clone, Copy, Debug, PartialEq, Eq, Default)]
pub enum Rate {
    /// 2400 bps（D-STAR、RATET 0・22）
    #[default]
    R2400,
    /// 2000 bps（RATET 31）を 2400 bps の並びへ広げたもの（落とした LSB は 0）
    R2000,
}

/// トーンフレームの形。
#[derive(Clone, Copy, Debug, PartialEq, Eq, Default)]
pub enum ToneFormat {
    /// AMBE-1000 の形（RATET 0。必ず DTMF）。D-STAR の既定
    #[default]
    Ambe1000Dtmf,
    /// AMBE-2000 の形（番号 8 ビット・振幅 8 ビット）
    Ambe2000,
}

/// 生の欄（解析用）。どの種類のフレームでも 48 ビットをこの欄に切って読める。
#[derive(Clone, Copy, Debug, PartialEq, Eq, Default)]
pub struct Fields {
    pub b0: u8,
    /// 有声/無声の番号（4 ビット）
    pub b1: u8,
    pub b2: u8,
    pub b3: u16,
    pub b4: u8,
    pub b5: u8,
    pub b6: u8,
    pub b7: u8,
    /// 高次係数 4 の上位 3 ビット（表の番号は `b8 << 1`）
    pub b8: u8,
}

/// トーンフレームの欄。
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ToneFields {
    /// AMBE-2000 の形: 番号 I（AMBE+ の番号。DTMF の並びは AMBE+2 と違う）と振幅 A
    Ambe2000 { index: u8, amplitude: u8 },
    /// AMBE-1000 の DTMF: 列 0..4（1 4 7 * / 2 5 8 0 / 3 6 9 # / A B C D の列）、行 0..4、振幅 A
    Dtmf { column: u8, row: u8, amplitude: u8 },
}

/// フレームの種類。
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Frame {
    /// 音声（b0 = 0–123。120–123 もとても低いピッチの普通の音声）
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
    /// 48 ビットを欄に切る（種類は見ない）。
    pub fn from_bits(s: &[u8; SPEECH_BITS]) -> Self {
        Self {
            b0: read(s, &B0) as u8,
            b1: read(s, &B1) as u8,
            b2: read(s, &B2) as u8,
            b3: read(s, &B3),
            b4: read(s, &B4) as u8,
            b5: read(s, &B5) as u8,
            b6: read(s, &B6) as u8,
            b7: read(s, &B7) as u8,
            b8: read(s, &B8) as u8,
        }
    }

    /// 欄 → 48 ビット（幅を超えるビットは捨てる）。
    pub fn to_bits(&self) -> [u8; SPEECH_BITS] {
        let mut s = [0u8; SPEECH_BITS];
        write(&mut s, &B0, self.b0 as u16);
        write(&mut s, &B1, self.b1 as u16);
        write(&mut s, &B2, self.b2 as u16);
        write(&mut s, &B3, self.b3);
        write(&mut s, &B4, self.b4 as u16);
        write(&mut s, &B5, self.b5 as u16);
        write(&mut s, &B6, self.b6 as u16);
        write(&mut s, &B7, self.b7 as u16);
        write(&mut s, &B8, self.b8 as u16);
        s
    }
}

/// AMBE-2000 の形のトーンの番号と振幅を読む（b0 は見ない）。
pub fn tone_ambe2000(s: &[u8; SPEECH_BITS], rate: Rate) -> (u8, u8) {
    let (id, amp) = match rate {
        Rate::R2400 => (&TONE_ID, &TONE_AMP),
        Rate::R2000 => (&TONE_ID_2000, &TONE_AMP_2000),
    };
    let top = TONE_TOP[read(s, &[6, 7, 8]) as usize];
    ((top << 5) | read(s, id) as u8, read(s, amp) as u8)
}

/// AMBE-1000 の DTMF を読む（b0 は見ない）。
pub fn tone_dtmf(s: &[u8; SPEECH_BITS]) -> ToneFields {
    ToneFields::Dtmf {
        column: read(s, &[6, 7]) as u8,
        row: read(s, &[8, 9]) as u8,
        amplitude: read(s, &[10, 11, 12, 13, 14, 15, 16, 17]) as u8,
    }
}

/// 48 ビット → フレーム。
pub fn unpack(s: &[u8; SPEECH_BITS], rate: Rate, tone: ToneFormat) -> Frame {
    let f = Fields::from_bits(s);
    match f.b0 {
        0..=123 => Frame::Voice(f),
        124 => Frame::Noise(f),
        126 => match tone {
            ToneFormat::Ambe1000Dtmf => Frame::Tone(tone_dtmf(s)),
            ToneFormat::Ambe2000 => {
                let (index, amplitude) = tone_ambe2000(s, rate);
                if crate::ambeplus::frame::tone_is_valid(index) {
                    Frame::Tone(ToneFields::Ambe2000 { index, amplitude })
                } else {
                    Frame::Erasure
                }
            }
        },
        _ => Frame::Erasure,
    }
}

/// フレーム → 48 ビット（2400 bps の並び）。消失は b0 = 125、ほかの欄は 0。トーンは b0 = 126 と番号・振幅、ほかは 0。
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
            match *t {
                ToneFields::Ambe2000 { index, amplitude } => {
                    let top = TONE_TOP
                        .iter()
                        .position(|&v| v == index >> 5)
                        .expect("TONE_TOP は 0..8 の並べ替え") as u16;
                    write(&mut s, &[6, 7, 8], top);
                    write(&mut s, &TONE_ID, (index & 0x1f) as u16);
                    write(&mut s, &TONE_AMP, amplitude as u16);
                }
                ToneFields::Dtmf {
                    column,
                    row,
                    amplitude,
                } => {
                    write(&mut s, &[6, 7], (column & 3) as u16);
                    write(&mut s, &[8, 9], (row & 3) as u16);
                    write(&mut s, &[10, 11, 12, 13, 14, 15, 16, 17], amplitude as u16);
                }
            }
            s
        }
    }
}

/// 2000 bps の 40 ビット → 2400 bps の並びの 48 ビット（落とした LSB = 0）。
pub fn spread_2000(t: &[u8; 40]) -> [u8; SPEECH_BITS] {
    let mut s = [0u8; SPEECH_BITS];
    let mut j = 0;
    for (p, v) in s.iter_mut().enumerate() {
        if !DROPPED_2000.contains(&(p as u8)) {
            *v = t[j] & 1;
            j += 1;
        }
    }
    s
}

/// 2400 bps の並びの 48 ビット → 2000 bps の 40 ビット（落とす LSB は捨てる）。
pub fn squeeze_2000(s: &[u8; SPEECH_BITS]) -> [u8; 40] {
    let mut t = [0u8; 40];
    let mut j = 0;
    for (p, &v) in s.iter().enumerate() {
        if !DROPPED_2000.contains(&(p as u8)) {
            t[j] = v & 1;
            j += 1;
        }
    }
    t
}

/// FEC の無い速度のインタリーブ（`ambeplus_fec.c`）: 戻り値の `pos[i]` = 直列のビット i のチャネルの位置（N ≤ 48）。
pub fn interleave_positions<const N: usize>() -> [usize; N] {
    let wide = N % 12;
    let width = |r: usize| N / 12 + usize::from(r < wide);
    let mut start = [0usize; 12];
    for r in 1..12 {
        start[r] = start[r - 1] + width(r - 1);
    }
    let mut pos = [0usize; N];
    let mut i = 0;
    for c in 0..=N / 12 {
        for (r, &st) in start.iter().enumerate() {
            if c < width(r) {
                pos[i] = st + c;
                i += 1;
            }
        }
    }
    pos
}

fn from_channel<const N: usize, const B: usize>(frame: &[u8; B]) -> [u8; N] {
    let pos = interleave_positions::<N>();
    core::array::from_fn(|i| (frame[pos[i] / 8] >> (7 - pos[i] % 8)) & 1)
}

fn to_channel<const N: usize, const B: usize>(serial: &[u8; N]) -> [u8; B] {
    let pos = interleave_positions::<N>();
    let mut out = [0u8; B];
    for (i, &p) in pos.iter().enumerate() {
        out[p / 8] |= (serial[i] & 1) << (7 - p % 8);
    }
    out
}

/// RATET 0 の 6 バイト → 直列の 48 音声ビット。
pub fn serial_from_r0(frame: &[u8; 6]) -> [u8; SPEECH_BITS] {
    from_channel::<SPEECH_BITS, 6>(frame)
}

/// 直列の 48 音声ビット → RATET 0 の 6 バイト。
pub fn r0_from_serial(s: &[u8; SPEECH_BITS]) -> [u8; 6] {
    to_channel::<SPEECH_BITS, 6>(s)
}

/// RATET 31 の 5 バイト → 2000 bps の直列の 40 ビット（[`spread_2000`] で 48 ビットへ広げて読む）。
pub fn serial_from_r31(frame: &[u8; 5]) -> [u8; 40] {
    from_channel::<40, 5>(frame)
}

/// 2000 bps の直列の 40 ビット → RATET 31 の 5 バイト。
pub fn r31_from_serial(t: &[u8; 40]) -> [u8; 5] {
    to_channel::<40, 5>(t)
}
