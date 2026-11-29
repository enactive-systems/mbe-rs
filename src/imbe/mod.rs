//! IMBE 7200x4400（全速度、APCO P25 Phase 1、TIA-102.BABA）。
//!
//! 層: [`fec`]（§7.3〜7.5 の符号・PN 変調・インタリーブ）→ [`frame`]（§7.1 の並べ替え、û0..û7 ⇄ b0..b_{L+2}）→
//! [`params`]（§6.1〜6.4、b → MBE パラメータ）→ [`decoder`]（§7.6〜7.8 の誤り推定・繰り返し・消音、§8〜9 の強調と平滑、§11 の合成）。
//! 合成（`crate::synth`）・強調と平滑（`crate::enhance`）は半速度と共有する。出自は `PROVENANCE.md` の第 2 期 課題 C。

pub mod decoder;
pub mod encoder;
pub mod fec;
pub mod frame;
pub mod params;
pub mod quantize;

/// û0..û7 のビット幅（§7.1: û0..û3 は 12、û4..û6 は 11、û7 は 7。合計 88）。
pub const U_WIDTHS: [u8; 8] = [12, 12, 12, 12, 11, 11, 11, 7];
/// 符号ベクトル c0..c7 のビット幅（§7.3: Golay(23,12) ×4、Hamming(15,11) ×3、符号化しない 7）。合計 144。
pub const C_WIDTHS: [u8; 8] = [23, 23, 23, 23, 15, 15, 15, 7];
/// 1 フレームのチャネルのビット数（§7.5、72 ダイビット）。
pub const FRAME_BITS: usize = 144;
/// 高調波の本数の範囲（式 47 で b0 = 0..=207 から出る値）。
pub const L_MIN: usize = 9;
pub const L_MAX: usize = 56;
/// 欄 b0..b_{L+2} の最大の本数（L = 56 で 59）。
pub const MAX_FIELDS: usize = L_MAX + 3;
/// 音声として有効な b0 の上限（§6.1・§7.7: 208..=255 は予約＝無効）。
pub const MAX_VOICE_B0: u8 = 207;

/// 誤り訂正の結果（§7.6）。
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct FecResult {
    /// û0..û7（各語は下位詰め、MSB が §7.1 の「ビット N−1」）
    pub info: [u16; 8],
    /// ε0..ε6（§7.6）= 各符号ベクトルの誤り訂正が受信した硬判定から変えたビット数（パリティ部も数える）。
    /// 硬判定（`fec::decode`）では訂正したビット数（Golay 0..=3、Hamming 0..=1）。
    /// 軟判定（`fec::decode_soft`）では選んだ符号語と硬判定（LLR の符号）のハミング距離で、硬判定の訂正能力を超えうる
    /// （Golay は Chase-II で最大 8、Hamming は最尤で最大 15）。û7 は符号化しないので ε7 は無い。
    pub errors: [u8; 7],
    /// 軟判定の誤り訂正の結果か（復号器が §7.7 の規則を選ぶのに使う。`decoder::RepeatRule`）。
    pub soft: bool,
}

impl FecResult {
    /// ε_T = ε0 + … + ε6（式 95）
    pub fn error_total(&self) -> u32 {
        self.errors.iter().map(|&e| e as u32).sum()
    }
}

/// 音声フレームの生の欄。
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct VoiceFields {
    /// L̃（b0 から式 46・47 で決まる本数。9..=56）
    pub l: u8,
    /// b0..b_{L+2}（添字 L+3 以降は 0）。幅は [`frame::field_widths`]。
    pub b: [u16; MAX_FIELDS],
}

impl VoiceFields {
    /// 同期ビット b_{L+2}（§6.5）
    pub fn sync(&self) -> bool {
        self.b[self.l as usize + 2] & 1 == 1
    }
}

/// 欄の分解結果。
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ImbeFrame {
    Voice(VoiceFields),
    /// b0 が 208..=255（§6.1 で予約、§7.7 で無効）。b0 以外の欄は L が決まらないので読めない。
    Invalid {
        b0: u8,
    },
    /// 伝送路で失われたフレーム（`decoder::Decoder::decode_lost`）
    Lost,
}
