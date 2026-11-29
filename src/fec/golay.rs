//! Golay(23,12) / 拡張 Golay(24,12)（BABA-1 §5.2）。
//!
//! 出自:
//! - 生成行列 G23,12・G24,12 は BABA-1 §5.2（式 47・48 の下、印刷 15〜16 ページ）の行列を転記した
//!   [`G23_PARITY_ROWS`]。行列の左端の列が MSB で、行 1 がデータの MSB に当たる（同節の注記）。
//!   G24,12 は G23,12 の各行の LSB 側に 1 ビット足したもので、足したビットは行の重さを偶数にする
//!   （＝符号語全体を偶パリティにする）。転記は単体試験で巡回符号の生成多項式
//!   g(x) = x^11+x^10+x^6+x^5+x^4+x^2+1（0xC75）の剰余 x^(22-r) mod g と一致することを確かめている。
//! - 硬判定の復号は一般的な手法（Golay(23,12) は完全符号なので、11 ビットのシンドロームと
//!   重さ 3 以下の誤りパターン 2048 個が一対一に対応する。その表を引く）。
//!   拡張 Golay は先頭 23 ビットを Golay(23,12) で直し、全体の偶パリティで 4 誤りを検出する。
//! - 軟判定の復号は Chase-II（信頼度の低い [`CHASE_BITS`] 本のビットの反転 2^5 通りそれぞれを硬判定で復号し、
//!   硬判定ビットとの食い違いの |LLR| の和が最小の符号語を採る）。出自・選んだ理由は `PROVENANCE.md`。
//!
//! 向き: 符号語は u32 の下位に右詰めし、データが上位 12 ビット・パリティが下位（t102 の符号ベクトルと同じ）。

/// G23,12 のパリティ部（11 列）。添字 0 が行列の 1 行目（データの MSB）、各値の MSB が左端の列。
pub const G23_PARITY_ROWS: [u16; 12] = [
    0b110_0011_1010,
    0b011_0001_1101,
    0b111_1011_0100,
    0b011_1101_1010,
    0b001_1110_1101,
    0b110_1100_1100,
    0b011_0110_0110,
    0b001_1011_0011,
    0b110_1110_0011,
    0b101_0100_1011,
    0b100_1001_1111,
    0b100_0111_0101,
];

/// 生成多項式 g(x)（G23,12 と同じ符号を巡回符号として見たもの）。シンドロームの計算に使う。
const GENERATOR: u32 = 0xC75;

/// Chase 復号で反転を試す、信頼度の低いビットの本数。
pub const CHASE_BITS: usize = 5;

/// 23 ビットの語を g(x) で割った剰余（11 ビット）。符号語なら 0。
const fn syndrome(word: u32) -> u32 {
    let mut r = word & 0x7f_ffff;
    let mut i = 22;
    while i >= 11 {
        if (r >> i) & 1 == 1 {
            r ^= GENERATOR << (i - 11);
        }
        i -= 1;
    }
    r
}

/// シンドローム → 重さ 3 以下の誤りパターン。
static SYNDROME_TABLE: [u32; 2048] = build_syndrome_table();

const fn build_syndrome_table() -> [u32; 2048] {
    let mut t = [0u32; 2048];
    let mut a = 0;
    while a < 23 {
        let ea = 1u32 << a;
        t[syndrome(ea) as usize] = ea;
        let mut b = a + 1;
        while b < 23 {
            let eb = ea | 1 << b;
            t[syndrome(eb) as usize] = eb;
            let mut c = b + 1;
            while c < 23 {
                let ec = eb | 1 << c;
                t[syndrome(ec) as usize] = ec;
                c += 1;
            }
            b += 1;
        }
        a += 1;
    }
    t
}

/// G23,12 のパリティ（11 ビット）。
fn parity23(data: u16) -> u32 {
    let mut p = 0u16;
    for (r, row) in G23_PARITY_ROWS.iter().enumerate() {
        if (data >> (11 - r)) & 1 == 1 {
            p ^= row;
        }
    }
    p as u32
}

/// 12 ビットのデータ → 23 ビットの符号語（データが上位）。
pub fn golay23_encode(data: u16) -> u32 {
    let d = (data & 0xfff) as u32;
    (d << 11) | parity23(data & 0xfff)
}

/// 23 ビットの語を復号する。戻り値は (訂正後のデータ, 訂正したビット数 0..=3)。
/// 完全符号なので訂正不能は無い（4 誤り以上は別の符号語へ誤訂正する）。
pub fn golay23_decode(word: u32) -> (u16, u8) {
    let w = word & 0x7f_ffff;
    let e = SYNDROME_TABLE[syndrome(w) as usize];
    (((w ^ e) >> 11) as u16, e.count_ones() as u8)
}

/// 12 ビットのデータ → 24 ビットの拡張 Golay 符号語（データが上位、末尾が全体の偶パリティ）。
pub fn golay24_encode(data: u16) -> u32 {
    let c = golay23_encode(data);
    (c << 1) | (c.count_ones() & 1)
}

/// 24 ビットの語を復号する。戻り値は (データ, 訂正・検出したビット数, 訂正不能)。
/// 4 誤りは必ず検出し、そのときは訂正数 4・訂正不能 = true（データは誤訂正したもの）。
pub fn golay24_decode(word: u32) -> (u16, u8, bool) {
    let w = word & 0xff_ffff;
    let (data, n) = golay23_decode(w >> 1);
    let parity_bit = w & 1;
    let expected = golay23_encode(data).count_ones() & 1;
    let n = n + u8::from(parity_bit != expected);
    (data, n, n >= 4)
}

/// LLR の配列（index 0 が符号語の MSB、正なら 1 らしい）の硬判定。
fn hard_decision(llr: &[f32]) -> u32 {
    llr.iter().fold(0u32, |a, &v| (a << 1) | u32::from(v > 0.0))
}

/// 信頼度（|LLR|）の低い順に `CHASE_BITS` 本のビット位置（語のビット番号）を返す。
fn least_reliable(llr: &[f32]) -> [u32; CHASE_BITS] {
    let n = llr.len();
    debug_assert!(n <= 24, "Golay の語は 24 ビットまで");
    let mut idx: [usize; 24] = core::array::from_fn(|i| i);
    let idx = &mut idx[..n];
    // 同じ |LLR| では添字の小さい方を先にする（決定的にするため）
    idx.sort_by(|&a, &b| llr[a].abs().total_cmp(&llr[b].abs()).then(a.cmp(&b)));
    core::array::from_fn(|k| (n - 1 - idx[k]) as u32)
}

/// 符号語 `cand` と硬判定 `hard` の食い違いの |LLR| の和（Chase の評価値。小さいほど良い）。
fn discrepancy(llr: &[f32], hard: u32, cand: u32) -> f32 {
    let n = llr.len();
    let diff = hard ^ cand;
    (0..n)
        .filter(|&i| (diff >> (n - 1 - i)) & 1 == 1)
        .map(|i| llr[i].abs())
        .sum()
}

/// Chase-II の詳しい結果（規則の比べ方・信頼度の指標に使う）。
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ChaseDetail {
    /// 選んだ符号語（語の右詰め）
    pub codeword: u32,
    /// 選んだ符号語と硬判定のハミング距離
    pub distance: u8,
    /// 選んだ符号語の評価値（硬判定との食い違いの |LLR| の和）
    pub metric: f32,
    /// 試験パターンで見つかった 2 番目に良い（選んだものと違う）符号語の評価値。候補が 1 つだけなら `f32::INFINITY`。
    pub runner_up: f32,
    /// 語の |LLR| の平均（評価値を尺度に依らない値にするため）
    pub mean_abs: f32,
}

/// Chase-II の本体。`decode_candidate` は硬判定の語（試験パターンで反転済み）から符号語を作る。
fn chase(llr: &[f32], decode_candidate: impl Fn(u32) -> u32) -> ChaseDetail {
    let hard = hard_decision(llr);
    let lrb = least_reliable(llr);
    let mut best = decode_candidate(hard);
    let mut best_metric = discrepancy(llr, hard, best);
    let mut second = f32::INFINITY;
    for t in 1u32..(1 << CHASE_BITS) {
        let mut flip = 0u32;
        for (k, &pos) in lrb.iter().enumerate() {
            if (t >> k) & 1 == 1 {
                flip |= 1 << pos;
            }
        }
        let cand = decode_candidate(hard ^ flip);
        if cand == best {
            continue;
        }
        let m = discrepancy(llr, hard, cand);
        if m < best_metric {
            second = best_metric;
            best = cand;
            best_metric = m;
        } else if m < second {
            second = m;
        }
    }
    let mean_abs = llr.iter().map(|v| v.abs()).sum::<f32>() / llr.len() as f32;
    ChaseDetail {
        codeword: best,
        distance: (best ^ hard).count_ones() as u8,
        metric: best_metric,
        runner_up: second,
        mean_abs,
    }
}

/// Golay(23,12) の Chase-II の詳しい結果。
pub fn golay23_chase(llr: &[f32; 23]) -> ChaseDetail {
    chase(llr, |w| golay23_encode(golay23_decode(w).0))
}

/// 拡張 Golay(24,12) の Chase-II の詳しい結果（候補は先頭 23 ビットを直して偶パリティを付け直した符号語）。
pub fn golay24_chase(llr: &[f32; 24]) -> ChaseDetail {
    chase(llr, |w| golay24_encode(golay23_decode(w >> 1).0))
}

/// Golay(23,12) の軟判定復号（Chase-II）。`llr[i]` は符号語のビット (22-i) の対数尤度比で、正なら 1 らしい。
/// 戻り値は (データ, 選んだ符号語と硬判定の違うビット数)。
pub fn golay23_decode_soft(llr: &[f32; 23]) -> (u16, u8) {
    let d = golay23_chase(llr);
    ((d.codeword >> 11) as u16, d.distance)
}

/// 拡張 Golay(24,12) の軟判定復号（Chase-II）。`llr[i]` は符号語のビット (23-i) の対数尤度比。
/// 候補は先頭 23 ビットを Golay(23,12) で直して偶パリティを付け直した符号語なので、常に正しい符号語になる。
/// 戻り値は (データ, 硬判定と違うビット数, 訂正不能)。訂正不能は「違うビット数が 4 以上」
/// （硬判定の復号で 4 誤りを検出したときと同じ扱い。BABA-1 §5.6 は ε0 ≥ 4 でフレームを繰り返す）。
/// 違うビット数は最大 4 + `CHASE_BITS` まで出る（硬判定の訂正能力 3 を超える）。§5.6 との関係は `halfrate::fec` の doc。
pub fn golay24_decode_soft(llr: &[f32; 24]) -> (u16, u8, bool) {
    let d = golay24_chase(llr);
    ((d.codeword >> 12) as u16, d.distance, d.distance >= 4)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// 規格の生成行列の転記が、巡回符号 g(x) の x^(22-r) mod g と一致する（転記の誤りの検出）。
    #[test]
    fn spec_generator_rows_equal_cyclic_remainders() {
        for (r, &row) in G23_PARITY_ROWS.iter().enumerate() {
            assert_eq!(row as u32, syndrome(1 << (22 - r)), "行 {}", r + 1);
        }
    }

    /// シンドローム表は 2048 個すべて埋まっている（完全符号）。
    #[test]
    fn syndrome_table_is_complete() {
        let filled = SYNDROME_TABLE.iter().filter(|&&e| e != 0).count();
        assert_eq!(filled, 2047); // シンドローム 0 だけが誤りなし
    }
}
