//! RATET 26（AMBE+ 4000 + 2400 FEC）の誤り訂正: 128 チャネルビット ⇄ 80 音声ビット。
//!
//! # 出自
//! ambe2-c の `ambeplus_fec.c`（MIT。作者がチップのフレームから取り出した手順、PROVENANCE.md 第 2 期 A1）を読んで書いた。
//! 誤り訂正の手順はこのリポジトリの `scripts/t79/ambe4000.py`（ARIB STD-T79 の Decode4000 の独立実装）とも一致する
//! （インタリーブの全 128 位置を試験 `interleave_matches_t79_chanpos` で突き合わせる）。
//!
//! - 音声ビット s[0..80) はチップの直列（優先度）順。先頭 36 ビットを K=7・レート 1/2 の畳み込み符号
//!   （生成多項式 171・133（8 進）= タップ 0x4f・0x6d、レジスタのビット k = k 個前の入力）でゼロ終端（テール 6）して 84 ビット、
//!   残り 44 ビットは保護なしでそのあとに続く: 直列 = conv(s[0..36)) ++ s[36..80)（84 + 44 = 128）。
//! - インタリーブ: 直列を 12 行へ列ごとに書き込み（先頭 128 mod 12 = 8 行が 1 ビット長い = 11 ビット、残り 4 行は 10 ビット）、
//!   行ごとに読み出す。チャネルフレームは MSB 先頭（`crates/ambe-plus` の `decode_r26` に渡す 16 バイトと同じ並び）。
//! - ビタビ復号は終端したトレリスの最尤（軟判定はビットの食い違いの |LLR| の和、硬判定はハミング距離）。
//!   同点は後の前状態（最も古い入力が 1 の方）を採る（`ambeplus_fec.c` の注記「チップと同じ」）。
//! - 訂正数 = 符号化部 84 ビットのうち、復号した 36 ビットを符号化し直した語と受信の硬判定が食い違うビット数
//!   （`scripts/t79/ambe4000.py` の `decode4000` の dist と同じ量）。

/// チャネルフレームのビット数。
pub const CHANNEL_BITS: usize = 128;
/// 音声ビット数。
pub const SPEECH_BITS: usize = 80;
/// 畳み込み符号で守る音声ビット数。
pub const PROTECTED_BITS: usize = 36;
/// ゼロ終端のテール。
const TAIL: usize = 6;
/// 符号化部のビット数（(36 + 6) × 2）。
pub const CODED_BITS: usize = 2 * (PROTECTED_BITS + TAIL);
/// インタリーブの行数。
const ROWS: usize = 12;
/// 生成多項式 171・133（8 進）のタップ（レジスタのビット k = k 個前の入力）。
const TAPS: [u32; 2] = [0x4f, 0x6d];

/// 誤り訂正の結果。
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct FecOutput {
    /// 音声ビット（0/1、直列順）
    pub speech: [u8; SPEECH_BITS],
    /// 訂正したチャネルビット数（符号化部 84 ビットのうち。保護なしの 44 ビットは数えない）
    pub corrected: u32,
}

/// インタリーブの位置: 直列のビット i はチャネルのビット `pos[i]` に置く。
pub fn interleave_positions() -> [u8; CHANNEL_BITS] {
    let wide = CHANNEL_BITS % ROWS;
    let mut width = [0usize; ROWS];
    let mut start = [0usize; ROWS];
    for r in 0..ROWS {
        width[r] = CHANNEL_BITS / ROWS + usize::from(r < wide);
        if r + 1 < ROWS {
            start[r + 1] = start[r] + width[r];
        }
    }
    let mut pos = [0u8; CHANNEL_BITS];
    let mut i = 0;
    for c in 0..=CHANNEL_BITS / ROWS {
        for r in 0..ROWS {
            if c < width[r] {
                pos[i] = (start[r] + c) as u8;
                i += 1;
            }
        }
    }
    pos
}

fn parity7(v: u32) -> u8 {
    ((v & 0x7f).count_ones() & 1) as u8
}

/// 畳み込み符号の出力 2 ビット（レジスタ `reg` は 7 ビット、ビット 0 が最新の入力）。
fn conv_out(reg: u32) -> [u8; 2] {
    [parity7(reg & TAPS[0]), parity7(reg & TAPS[1])]
}

/// 36 ビットを符号化して 84 ビット（ゼロ終端）。
pub fn conv_encode(u: &[u8; PROTECTED_BITS]) -> [u8; CODED_BITS] {
    let mut out = [0u8; CODED_BITS];
    let mut reg = 0u32;
    for t in 0..PROTECTED_BITS + TAIL {
        let b = if t < PROTECTED_BITS {
            u32::from(u[t] & 1)
        } else {
            0
        };
        reg = ((reg << 1) | b) & 0x7f;
        let o = conv_out(reg);
        out[2 * t] = o[0];
        out[2 * t + 1] = o[1];
    }
    out
}

/// 終端したトレリスの最尤復号。`soft[i] > 0` がビット 1、大きさが確からしさ。
pub fn viterbi(soft: &[f32; CODED_BITS]) -> [u8; PROTECTED_BITS] {
    const INF: f32 = f32::INFINITY;
    let mut metric = [INF; 64];
    metric[0] = 0.0;
    let mut path = [0u64; 64];
    for t in 0..PROTECTED_BITS + TAIL {
        let mut next = [INF; 64];
        let mut npath = [0u64; 64];
        let inputs = if t < PROTECTED_BITS { 2 } else { 1 };
        for s in 0..64u32 {
            let m0 = metric[s as usize];
            if m0 == INF {
                continue;
            }
            for b in 0..inputs {
                let reg = (s << 1) | b;
                let ns = (reg & 63) as usize;
                let o = conv_out(reg);
                let mut m = m0;
                for p in 0..2 {
                    let x = soft[2 * t + p];
                    if u8::from(x > 0.0) != o[p] {
                        m += x.abs();
                    }
                }
                // 同点は後の前状態（最も古い入力が 1）
                if m <= next[ns] {
                    next[ns] = m;
                    npath[ns] = path[s as usize] | ((b as u64) << t);
                }
            }
        }
        metric = next;
        path = npath;
    }
    let mut u = [0u8; PROTECTED_BITS];
    for (t, ut) in u.iter_mut().enumerate() {
        *ut = ((path[0] >> t) & 1) as u8;
    }
    u
}

/// 80 音声ビット → 128 チャネルビット。
pub fn encode(speech: &[u8; SPEECH_BITS]) -> [u8; CHANNEL_BITS] {
    let pos = interleave_positions();
    let mut serial = [0u8; CHANNEL_BITS];
    let mut u = [0u8; PROTECTED_BITS];
    for (d, s) in u.iter_mut().zip(speech.iter()) {
        *d = s & 1;
    }
    serial[..CODED_BITS].copy_from_slice(&conv_encode(&u));
    for i in PROTECTED_BITS..SPEECH_BITS {
        serial[CODED_BITS + i - PROTECTED_BITS] = speech[i] & 1;
    }
    let mut ch = [0u8; CHANNEL_BITS];
    for i in 0..CHANNEL_BITS {
        ch[pos[i] as usize] = serial[i];
    }
    ch
}

/// 軟判定の復号（`llr[i] > 0` がチャネルビット i = 1）。
pub fn decode_soft(llr: &[f32; CHANNEL_BITS]) -> FecOutput {
    let pos = interleave_positions();
    let mut serial = [0.0f32; CHANNEL_BITS];
    for i in 0..CHANNEL_BITS {
        serial[i] = llr[pos[i] as usize];
    }
    let mut coded = [0.0f32; CODED_BITS];
    coded.copy_from_slice(&serial[..CODED_BITS]);
    let u = viterbi(&coded);
    let re = conv_encode(&u);
    let corrected = re
        .iter()
        .zip(coded.iter())
        .filter(|&(&r, &x)| r != u8::from(x > 0.0))
        .count() as u32;
    let mut speech = [0u8; SPEECH_BITS];
    speech[..PROTECTED_BITS].copy_from_slice(&u);
    for i in PROTECTED_BITS..SPEECH_BITS {
        speech[i] = u8::from(serial[CODED_BITS + i - PROTECTED_BITS] > 0.0);
    }
    FecOutput { speech, corrected }
}

/// 硬判定の復号（チャネルビット 0/1）。
pub fn decode(channel: &[u8; CHANNEL_BITS]) -> FecOutput {
    let llr: [f32; CHANNEL_BITS] =
        core::array::from_fn(|i| if channel[i] & 1 == 1 { 1.0 } else { -1.0 });
    decode_soft(&llr)
}

/// 16 バイト（MSB 先頭）→ 128 ビット。
pub fn bits_from_bytes(bytes: &[u8; 16]) -> [u8; CHANNEL_BITS] {
    core::array::from_fn(|i| (bytes[i / 8] >> (7 - i % 8)) & 1)
}

/// 128 ビット → 16 バイト（MSB 先頭）。
pub fn bytes_from_bits(bits: &[u8; CHANNEL_BITS]) -> [u8; 16] {
    let mut b = [0u8; 16];
    for (i, &v) in bits.iter().enumerate() {
        if v & 1 == 1 {
            b[i / 8] |= 1 << (7 - i % 8);
        }
    }
    b
}
