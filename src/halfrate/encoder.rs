//! 半速度（AMBE+2 3600x2450）の符号器: PCM（160 サンプル）→ 分析（BABA §5、`crate::analysis`）→ 量子化（BABA-1 §4、[`quantize`]）
//! → 並べ替え（BABA-1 §5.1、`frame::pack`）→ 誤り訂正の符号化・変調（§5.2〜5.3、`fec::encode`）。
//!
//! 予測の記憶は復号器と同じ `params::ParamDecoder` に量子化した欄を通して持つ（復号器の γ̃(−1)・Λ̃l(−1)・L̃(−1) と
//! ビット単位で同じ値。BABA-1 §4.3 の「符号器は復号器を真似る」）。
//! §5.4 のビットインタリーブ（付属書 H の 72 ビット）は復号側と同じく範囲外（空中の並びは呼び出し側、例えば t102）。
//!
//! 遅延: 分析は入力より [`crate::analysis::LOOKAHEAD`] = 480 サンプル（3 フレーム）遅れる。最初の 3 フレームは入力の前の無音を符号化する。
//!
//! 本実装は無音（b0 = 124）・消失・トーンのフレームを出さない（入力が無音でも音声フレームとして符号化する。BABA-1 は
//! 無音のフレームをいつ送るかを定めていない）。

use super::frame;
use super::params::ParamDecoder;
use super::quantize::{self, Memory, Trace};
use super::{HalfRateFrame, VoiceFields, fec};
use crate::analysis::{Analysis, Analyzer, resample};
use crate::types::{FRAME_SAMPLES, MbeParams};

/// 1 フレームの符号化の結果。
#[derive(Clone, Debug)]
pub struct Encoded {
    /// 欄 b0..b8
    pub fields: VoiceFields,
    /// û0..û3（BABA-1 §5.1）
    pub info: [u16; 4],
    /// 符号ベクトル c0..c3（変調の後。§5.2〜5.3）
    pub vectors: [u32; 4],
    /// 復号器が再構成するパラメータ（強調の前。`params::ParamDecoder::decode_voice` の値）
    pub params: MbeParams,
    /// 量子化に渡した値（付属書 A の ω0・L の格子へ写した分析の値）
    pub target: MbeParams,
    /// 量子化の途中の値
    pub trace: Trace,
}

/// 半速度の符号器。
#[derive(Clone, Debug)]
pub struct Encoder {
    analyzer: Analyzer,
    params: ParamDecoder,
    mem: Memory,
}

impl Default for Encoder {
    fn default() -> Self {
        Self::new()
    }
}

impl Encoder {
    pub fn new() -> Self {
        Self {
            analyzer: Analyzer::new(),
            params: ParamDecoder::new(),
            mem: Memory::new(),
        }
    }

    /// 160 サンプルを符号化する（分析は 480 サンプル前を中心とするフレーム）。
    pub fn encode(&mut self, pcm: &[i16; FRAME_SAMPLES]) -> (Encoded, Analysis) {
        let a = self.analyzer.push(pcm);
        let e = self.encode_params(&a.to_params());
        (e, a)
    }

    /// MBE パラメータ（`w0`・`l`・`voiced`・`m` を使う。単位は BABA §5.3 の M̂l）を量子化して符号化する。
    /// 分析を通さずにパラメータから直接ビット列を作る入口（解析・試験用）。予測の記憶は進む。
    pub fn encode_params(&mut self, p: &MbeParams) -> Encoded {
        let b0 = quantize::b0_of(p.w0);
        let target = resample(p, quantize::w0_of(b0), quantize::l_of(b0));
        let (fields, trace) = quantize::quantize(b0, &target, &self.mem);
        let params = self.params.decode_voice(&fields);
        self.mem.update(&params);
        let info = frame::pack(&HalfRateFrame::Voice(fields));
        let vectors = fec::encode(info);
        Encoded {
            fields,
            info,
            vectors,
            params,
            target,
            trace,
        }
    }
}
