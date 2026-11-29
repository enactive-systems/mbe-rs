//! 全速度（IMBE 7200x4400）の符号器: PCM（160 サンプル）→ 分析（BABA §5、`crate::analysis`）→ 量子化（§6、[`quantize`]）
//! → 並べ替え（§7.1、`frame::pack`）→ 誤り訂正の符号化・PN 変調（§7.3〜7.4、`fec::encode`）→ インタリーブ（§7.5、`fec::interleave`）。
//!
//! 予測の記憶は復号器と同じ `params::ParamDecoder` に量子化した欄を通して持つ（復号器が再構成する log2 M̃l(−1)・L̃(−1) と
//! ビット単位で同じ値。§6.3 末尾の「符号器は復号器を真似る」）。
//!
//! 遅延: 分析は前向きのピッチ追跡のために入力より [`crate::analysis::LOOKAHEAD`] = 480 サンプル（3 フレーム）遅れる。
//! 最初の 3 フレームは入力の前の無音（0）を符号化する。
//!
//! 本実装は無音・トーンのフレームを出さない（全速度にはトーンのフレームが無く、b0 = 208..=255 は予約。§6.1）。

use super::fec;
use super::frame;
use super::params::ParamDecoder;
use super::quantize::{self, Trace};
use super::{FRAME_BITS, VoiceFields};
use crate::analysis::{Analysis, Analyzer, resample};
use crate::types::{FRAME_SAMPLES, MbeParams};

/// 1 フレームの符号化の結果。
#[derive(Clone, Debug)]
pub struct Encoded {
    /// 欄 b0..b_{L+2}
    pub fields: VoiceFields,
    /// û0..û7（§7.1）
    pub info: [u16; 8],
    /// 符号ベクトル c0..c7（PN 変調の後。§7.3〜7.4）
    pub vectors: [u32; 8],
    /// チャネルの 144 ビット（インタリーブの後。§7.5）
    pub bits: [u8; FRAME_BITS],
    /// 復号器が再構成するパラメータ（強調の前。`params::ParamDecoder::decode_voice` の値）
    pub params: MbeParams,
    /// 量子化に渡した値（ω̃0・L̃ の格子へ写した分析の値）
    pub target: MbeParams,
    /// 量子化の途中の値
    pub trace: Trace,
}

/// 全速度の符号器。
#[derive(Clone, Debug)]
pub struct Encoder {
    analyzer: Analyzer,
    params: ParamDecoder,
    /// 次のフレームの同期ビット（式 80: 初期化後の最初のフレームは 0）
    sync: bool,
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
            sync: false,
        }
    }

    /// 160 サンプルを符号化する（分析は 480 サンプル前を中心とするフレーム）。
    pub fn encode(&mut self, pcm: &[i16; FRAME_SAMPLES]) -> (Encoded, Analysis) {
        let a = self.analyzer.push(pcm);
        let e = self.encode_params(&a.to_params());
        (e, a)
    }

    /// MBE パラメータ（`w0`・`l`・`voiced`・`m` を使う。単位は BABA §5.3 の M̂l）を量子化して符号化する。
    /// 分析を通さずにパラメータから直接ビット列を作る入口（解析・試験用）。予測の記憶と同期ビットは進む。
    pub fn encode_params(&mut self, p: &MbeParams) -> Encoded {
        let b0 = quantize::b0_of(p.w0);
        let w0q = frame::w0_from_b0(b0);
        let l = frame::l_from_b0(b0);
        let target = resample(p, w0q, l);
        let (log2_prev, l_prev) = self.params.memory();
        let (fields, trace) = quantize::quantize(b0, &target, log2_prev, l_prev, self.sync);
        self.sync = !self.sync;
        let params = self.params.decode_voice(&fields);
        let info = frame::pack(&fields);
        let vectors = fec::encode(info);
        let bits = fec::interleave(&vectors);
        Encoded {
            fields,
            info,
            vectors,
            bits,
            params,
            target,
            trace,
        }
    }
}
