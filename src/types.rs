//! 方式をまたいで共有する型。

/// 1フレームの PCM サンプル数（8kHz・20ms）。
pub const FRAME_SAMPLES: usize = 160;
/// 高調波の本数の上限（BABA-1 付属書 A の最大）。
pub const MAX_L: usize = 56;

/// フレームの種類。
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum ParamKind {
    Voice,
    Silence,
    Erasure,
    Tone { index: u8, amplitude: u8 },
}

/// MBE モデルのパラメータ（解析用に公開する）。
#[derive(Clone, Debug)]
pub struct MbeParams {
    pub kind: ParamKind,
    /// 基本周波数 [rad/サンプル]
    pub w0: f32,
    /// 高調波の本数 L（1..=MAX_L）
    pub l: usize,
    /// 有声/無声。添字 1..=l を使う（0 は未使用）
    pub voiced: [bool; MAX_L + 1],
    /// 対数スペクトル振幅 Λ̃l（BABA-1 式 43。対数振幅の予測の記憶に入る値）。
    /// log2 M̃l ではない: 無声の高調波では log2 M̃l = Λ̃l + log2(0.2046/√ω0) ≠ Λ̃l（式 46）。
    pub log2_m: [f32; MAX_L + 1],
    /// 線形のスペクトル振幅 M̃l（BABA-1 式 46。無声の高調波の係数 0.2046/√ω0 を含む）。
    /// `halfrate::params` は強調の前の値を入れ、`enhance`（課題 5）が強調の後の値で上書きする。合成（`synth`）が使うのは上書き後の値。
    pub m: [f32; MAX_L + 1],
    /// 利得 γ（log2）
    pub gamma: f32,
}

impl MbeParams {
    /// 無音フレームの値（BABA-1 §4.1 式 1〜3: ω0 = 2π/32、L = 14、全高調波が無声）。
    /// スペクトル振幅は別途 §4.4 の手順で復号するので、ここでは 0 を置く。
    pub fn silence() -> Self {
        Self {
            kind: ParamKind::Silence,
            w0: 2.0 * std::f32::consts::PI / 32.0,
            l: 14,
            voiced: [false; MAX_L + 1],
            log2_m: [0.0; MAX_L + 1],
            m: [0.0; MAX_L + 1],
            gamma: 0.0,
        }
    }
}
