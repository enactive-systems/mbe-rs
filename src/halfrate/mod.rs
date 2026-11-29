//! AMBE+2 3600x2450（半速度、BABA-1）。

pub mod decoder;
pub mod encoder;
pub mod fec;
pub mod frame;
pub mod params;
pub mod quantize;

/// 欄 b0..b8 のビット幅（合計 49）。
pub const B_WIDTHS: [u8; 9] = [7, 5, 5, 9, 7, 5, 4, 4, 3];

/// 音声フレームの生の欄。
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct VoiceFields {
    pub b: [u16; 9],
}

/// トーンフレームの欄。
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct ToneFields {
    pub index: u8,
    pub amplitude: u8,
}

/// 欄の分解結果。
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum HalfRateFrame {
    Voice(VoiceFields),
    Erasure,
    Silence,
    Tone(ToneFields),
}

/// 誤り訂正の結果。
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct FecResult {
    /// û0(12) û1(12) û2(11) û3(14)、各語は下位詰め・MSB が最上位ビット
    pub info: [u16; 4],
    /// c0・c1 の ε0・ε1（BABA-1 §5.5）= 誤り訂正が受信した硬判定から変えたビット数（パリティ部も数える）。
    /// 硬判定（`fec::decode`）では訂正したビット数（c0 の 4 誤り検出では 4）。軟判定（`fec::decode_soft`）では、
    /// 選んだ符号語と硬判定（LLR の符号）のハミング距離で、硬判定の訂正能力を超えて c0 は 9・c1 は 8 まで取りうる。
    pub errors: [u8; 2],
    /// c0 の訂正不能。硬判定では拡張 Golay が 4 誤りを検出したとき、軟判定では選んだ符号語と硬判定の距離が 4 以上のとき
    /// （どちらも ε0 ≥ 4 と同じで、§5.6 の繰り返しの規則に掛かる）。
    pub c0_uncorrectable: bool,
    /// 軟判定の誤り訂正（`fec::decode_soft`）の結果か。復号器はこれで §5.6 の繰り返しの規則を選ぶ
    /// （`decoder::RepeatRule`。軟判定の ε は硬判定より大きく出るので、既定では軟判定用の閾値を使う）。
    pub soft: bool,
    /// 同じ受信語の硬判定（LLR の符号）を硬判定の誤り訂正（`fec::decode`）に掛けたときの ε0・ε1。
    /// 硬判定の結果では [`errors`](Self::errors) と同じ値。軟判定の結果で ε_R（式 56）をどちらの ε で更新するかを
    /// 復号器が選ぶのに使う（`decoder::ErrorRateRule`）。
    pub hard_errors: [u8; 2],
}

impl FecResult {
    /// ε0 + ε1
    pub fn error_total(&self) -> u32 {
        self.errors[0] as u32 + self.errors[1] as u32
    }

    /// 硬判定の ε0 + ε1（[`hard_errors`](Self::hard_errors) の和）
    pub fn hard_error_total(&self) -> u32 {
        self.hard_errors[0] as u32 + self.hard_errors[1] as u32
    }
}
