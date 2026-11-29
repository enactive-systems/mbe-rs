//! MBE 合成（BABA §11、付属書 A・C・I）。
//!
//! 入力は `MbeParams` の ω̃0・L̃・ṽl と、強調・平滑の後の線形振幅 M̄l（`p.m`）。`p.log2_m` は予測の記憶なので使わない。
//! 出力 s̃(n) は無声成分 s̃uv(n)（§11.2）と有声成分 s̃v(n)（§11.3）の和（式 142）で、
//! BABA §4 の入出力の規定（16 bit の線形 D/A、範囲 [−32768, 32767]、デジタル利得 1）により
//! **そのまま i16 の値**として扱う（`to_pcm` は丸めと飽和だけで倍率を掛けない）。
//!
//! # 無声の高調波の ω0 に依る係数をどの層が持つか
//! 本合成は BABA §11.2 を書かれたとおりに実装し、無声の帯の振幅には γw（式 121、ω0 に依らない定数）しか掛けない。
//! 式 120 は帯ごとに雑音のスペクトルを RMS で正規化して γw·M̄l にするので、M̄l は「帯のスペクトル密度」の単位で入る
//! （全速度の推定 BABA §5.3 式 44 が 1/Σ wR(n) で割った密度を出し、γw の Σ wR(n) がそれを戻す）。
//! 半速度（AMBE+2）は無声の振幅を有声と同じ単位で量子化するので、BABA-1 式 46 の 0.2046/√ω̃0 で密度の単位へ直す。
//! ⟹ その係数は **半速度のパラメータ復号（`halfrate::params`）が持ち、`p.m` に入れ済み**。ここでは掛けない（二重にしない）。
//! 全速度（IMBE）の復号器は BABA §5.3 の単位のまま M̃l を出すので、どの層にも係数は要らない。
//!
//! # 半フレームの合成（歩み 80。本実装の一般化、PROVENANCE.md 第 2 期 A2）
//! BABA §11 は歩み N = 160 で書かれている。AMBE+ 4000 は 1 フレームに前半・後半の 2 組のパラメータを持つので、
//! [`Synth::synthesize_halves`] は歩み N = 80 の合成を 2 回回す。替えるのは N に依る所だけ: 合成窓（付属書 I の台形を
//! 「|n| ≤ N/2 − 25 で 1、N/2 + 25 で 0」へ一般化、[`synthesis_window_for`]）、γw（式 121 の Σ wS² をその窓で、[`gamma_w_for`]）、
//! 式 126 の重ね合わせ、式 131〜138 の N、式 139 の N/2、雑音列を進める量（80）。歩み 160 の出力はこの一般化の前とビット単位で同じ。

use crate::types::{FRAME_SAMPLES, MAX_L, MbeParams};
use core::f32::consts::PI;

/// 1 フレームの合成の歩み（サンプル）。BABA §11 の N = 160。窓の端はこの N から N/2 ∓ 25 で決まる。
const N: usize = FRAME_SAMPLES;
/// 半フレームの歩み（AMBE+ 4000 の前半・後半フレーム。本実装の一般化、`Synth::synthesize_halves`）。
pub const HALF_SAMPLES: usize = FRAME_SAMPLES / 2;
const TAU: f32 = 2.0 * PI;
/// 合成窓 wS(n) が 0 でない範囲の端（付属書 I: n = −105..=105 = ±(N/2 + 25)、両端は 0）。
const WS_HALF: i32 = N as i32 / 2 + 25;
/// 雑音列 u(n) を持つ範囲 n = −105..=105（§11.2: 窓の長さ分。ρl(0) の u(l)、l ≤ 56 もこの範囲に入る）。
/// 歩みが 80 のときも同じ列を持ち、窓の範囲 n = −65..=65 だけを使う（雑音列は時刻の関数で、今の（半）フレームの中心を n = 0 に置く）。
const NOISE_LEN: usize = (2 * WS_HALF + 1) as usize;
/// 雑音列の配列で n = 0（今の（半）フレームの中心）に当たる添字。
const NOISE_CENTER: i32 = WS_HALF;
/// 式 118・125 の DFT 長。
const DFT: usize = 256;
const HALF_DFT: usize = DFT / 2;
/// 256 点の実 DFT を回す 128 点の複素 FFT の長さ。
const FFT: usize = DFT / 2;

/// 有声の発振器を回すブロックの長さ（サンプル）。ブロックの中は回転の表で並列に計算し、ブロックの頭だけ漸化で進める。
const BLK: usize = 8;
/// 有声の項を貯める配列の長さ（歩みの最大 N をブロックの倍数へ切り上げ）。
const ACC_LEN: usize = N.div_ceil(BLK) * BLK;

/// 合成の歩み（1 回の合成で出すサンプル数）ごとの窓の寸法。
///
/// 窓 wS(n) は付属書 I の台形を歩み S へ一般化したもの: |n| ≤ S/2 − 25 で 1、S/2 − 25 < |n| < S/2 + 25 で (S/2 + 25 − |n|)/50、
/// それより外で 0。S = 160 で付属書 I そのもの。どの S でも傾きの幅は 50 で、wS(n) + wS(n − S) = 1（0 ≤ n ≤ S）が成り立つ。
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct Geom {
    /// 歩み S
    n: usize,
    /// 窓が 0 でない範囲の端 S/2 + 25（両端は 0）
    ws_half: i32,
    /// 有声の項を貯めるブロック数（S をブロックの倍数へ切り上げ）
    acc_blks: usize,
    /// 前の（半）フレームの項（窓 wS(n)）が 0 でない n = 0..ws_half を覆うブロック数
    prev_blks: usize,
    /// 今の（半）フレームの項（窓 wS(n − S)）が 0 でない n = S − ws_half + 1..S の最初のブロック
    cur_first_blk: usize,
}

impl Geom {
    const fn new(n: usize) -> Self {
        let ws_half = n as i32 / 2 + 25;
        Self {
            n,
            ws_half,
            acc_blks: n.div_ceil(BLK),
            prev_blks: (ws_half as usize).div_ceil(BLK),
            cur_first_blk: (n - ws_half as usize + 1) / BLK,
        }
    }
}

const FULL: Geom = Geom::new(N);
const HALF: Geom = Geom::new(HALF_SAMPLES);

/// 付属書 C（ピッチ精密化窓 wR(n)、n = −110..=110）の総和 Σ wR(n)。
/// 付属書 C の 221 点を足した値（`tests/synth.rs` の `#[ignore]` 試験が抽出テキストから再計算して確かめる）。
const SUM_WR: f32 = 110.019872;
/// 同じく Σ wR²(n)。
const SUM_WR_SQ: f32 = 80.683623;

/// 合成窓 wS(n)（付属書 I）。
///
/// 台形: |n| ≤ 55 で 1、55 < |n| < 105 で (105 − |n|)/50（刻み 0.02）、|n| ≥ 105 で 0。
/// 付属書 I の表は n = −105..=105 だけを載せ、§11.2・§11.3 は範囲の外を 0 とみなすと定める。
/// 隣のフレームの窓 wS(n − 160) と足すと重なり（55 < n < 105）で 1 になる。
pub fn synthesis_window(n: i32) -> f32 {
    synthesis_window_for(n, N)
}

/// 歩み `step` の合成窓（付属書 I の台形の一般化。本実装の選択）: |n| ≤ step/2 − 25 で 1、
/// step/2 − 25 < |n| < step/2 + 25 で (step/2 + 25 − |n|)/50、それより外で 0。`step` = 160 で [`synthesis_window`]。
/// 傾きの幅 50 は付属書 I のまま（`step` = 80 では |n| ≤ 15 で 1、|n| ≥ 65 で 0）。wS(n) + wS(n − step) = 1（0 ≤ n ≤ step）。
pub fn synthesis_window_for(n: i32, step: usize) -> f32 {
    let half = step as i32 / 2 + 25;
    let flat = step as i32 / 2 - 25;
    let a = n.unsigned_abs() as i32;
    if a >= half {
        0.0
    } else if a <= flat {
        1.0
    } else {
        (half - a) as f32 / 50.0
    }
}

/// 無声音の倍率 γw（式 121）= Σ wR(n) · [Σ wS²(n) / Σ wR²(n)]^½。
pub fn gamma_w() -> f32 {
    gamma_w_for(N)
}

/// 歩み `step` の窓での γw（式 121 の Σ wS² をその窓で取る。本実装の選択）。
///
/// 式 120 は帯の雑音の DFT を RMS で γw·M̄l に揃える。窓を掛けた雑音の DFT の大きさは √Σ wS² に比例するので、
/// 逆 DFT した時間の値（窓が 1 の所）の大きさは γw/√Σ wS² に比例する ⟹ 式 121 の形（γw ∝ √Σ wS²）のまま窓だけを替えれば、
/// 無声成分の 1 サンプルあたりの電力は歩みに依らない。`step` = 80 で Σ wS² = 63.34（160 は 143.34）、γw ≈ 98.0（160 は 146.6）。
pub fn gamma_w_for(step: usize) -> f32 {
    let half = step as i32 / 2 + 25;
    let ws2: f32 = (-half + 1..half)
        .map(|n| synthesis_window_for(n, step).powi(2))
        .sum();
    SUM_WR * (ws2 / SUM_WR_SQ).sqrt()
}

/// 式 117 の生成式の列の平均。周期は全 53125 値（Hull–Dobell の条件を満たす）で、平均は (53125 − 1)/2 = 26562。
///
/// §11.2（PDF 74 ページ = 印刷 58 ページ）は「この雑音列の平均は任意でよい」と定めるので、
/// 式 118 で窓を掛ける前にこの値を引いた列（平均 ≈ 0）を使う。引かないと合成窓の主葉が第 1 帯へ DC を漏らし、
/// 低いピッチで第 1 高調波が無声のフレームに 100Hz 未満の成分が出る（式 120 の正規化で帯の中身が DC の漏れになる）。
/// 式 141 の ρl(0) は u(l) そのもの（0..53125 の値の一様分布を [−π, π) へ写す式）なので、平均を引かない値を使う。
const NOISE_MEAN: f32 = 26562.0;

/// 式 117 の雑音列の次の値: u(n+1) = (171·u(n) + 11213) mod 53125。
fn noise_next(u: u32) -> u32 {
    (171 * u + 11213) % 53125
}

/// 位相を [0, 2π) へ畳む（cos の値は変わらない。f32 の桁落ちを防ぐ）。
///
/// 値は `x.rem_euclid(TAU)` とビット単位で同じ（試験 `wrap_is_bit_identical_to_rem_euclid`）。
/// `rem_euclid` は libm の fmodf を呼んで遅いので、同じ値を融合積和で出す:
/// fmod(|x|, 2π) = |x| − q·2π は f32 で正確に表せるので、q を正しく選べば `mul_add` の 1 回の丸めは何も丸めない。
/// 負の x は fmod の値（−0 以下）に 2π を足す（`rem_euclid` と同じく、この足し算だけは丸める）。
/// 位相の状態 ψl・φl を前と同じビットのまま保つため（違う丸めの畳み方だと誤差がフレームをまたいで積もる）。
fn wrap(x: f32) -> f32 {
    let a = x.abs();
    let mut q = (a / TAU).floor();
    let mut r = (-q).mul_add(TAU, a);
    // a / TAU の丸めで q が 1 ずれたときに直す
    if r < 0.0 {
        q -= 1.0;
        r = (-q).mul_add(TAU, a);
    } else if r >= TAU {
        q += 1.0;
        r = (-q).mul_add(TAU, a);
    }
    // fmod は x の符号を持つ（−0 も）
    let r = r.copysign(x);
    if r < 0.0 { r + TAU } else { r }
}

/// 複素数（f64 の組 (実部, 虚部)）。有声の発振器の漸化で使う。
type C64 = (f64, f64);

fn cmul(a: C64, b: C64) -> C64 {
    (a.0 * b.0 - a.1 * b.1, a.0 * b.1 + a.1 * b.0)
}

/// e^{jx}
fn cis(x: f64) -> C64 {
    let (s, c) = x.sin_cos();
    (c, s)
}

/// 計算に使う表（フレームの状態ではないので `reset` で作り直さない）。
#[derive(Clone, Debug)]
struct Tables {
    /// wS(n)、n = 0..=N（|n| で引く。wS(n − N) は `ws[N − n]`）
    ws: [f32; N + 1],
    /// 歩み 80 の窓 wS(n)、n = 0..=80（`synthesis_window_for`）
    ws_half: [f32; HALF_SAMPLES + 1],
    /// 128 点 FFT の回転因子 e^{−j2πk/128}、k = 0..64（実部・虚部）
    fft_re: [f32; FFT / 2],
    fft_im: [f32; FFT / 2],
    /// 128 点 FFT のビット反転の並べ替え
    bitrev: [u8; FFT],
    /// 256 点の実 DFT を 128 点の複素 FFT から組む因子 e^{−j2πm/256}、m = 0..=128
    split_re: [f32; HALF_DFT + 1],
    split_im: [f32; HALF_DFT + 1],
    /// γw（式 121）
    gamma_w: f32,
    /// 歩み 80 の窓での γw（`gamma_w_for`）
    gamma_w_half: f32,
}

impl Tables {
    fn new() -> Self {
        let mut ws = [0.0f32; N + 1];
        for (n, w) in ws.iter_mut().enumerate() {
            *w = synthesis_window(n as i32);
        }
        let mut ws_half = [0.0f32; HALF_SAMPLES + 1];
        for (n, w) in ws_half.iter_mut().enumerate() {
            *w = synthesis_window_for(n as i32, HALF_SAMPLES);
        }
        // 回転因子は f64 で計算して丸める（f32 の三角関数の誤差を表に持ち込まない）
        let mut fft_re = [0.0f32; FFT / 2];
        let mut fft_im = [0.0f32; FFT / 2];
        for k in 0..FFT / 2 {
            let (s, c) = (-core::f64::consts::TAU * k as f64 / FFT as f64).sin_cos();
            fft_re[k] = c as f32;
            fft_im[k] = s as f32;
        }
        let bits = FFT.trailing_zeros();
        let mut bitrev = [0u8; FFT];
        for (k, b) in bitrev.iter_mut().enumerate() {
            *b = ((k as u32).reverse_bits() >> (32 - bits)) as u8;
        }
        let mut split_re = [0.0f32; HALF_DFT + 1];
        let mut split_im = [0.0f32; HALF_DFT + 1];
        for m in 0..=HALF_DFT {
            let (s, c) = (-core::f64::consts::TAU * m as f64 / DFT as f64).sin_cos();
            split_re[m] = c as f32;
            split_im[m] = s as f32;
        }
        Self {
            ws,
            ws_half,
            fft_re,
            fft_im,
            bitrev,
            split_re,
            split_im,
            gamma_w: gamma_w(),
            gamma_w_half: gamma_w_for(HALF_SAMPLES),
        }
    }

    /// 歩み `g` の窓 wS(n)、n = 0..=S と γw。
    fn window(&self, g: &Geom) -> (&[f32], f32) {
        if g.n == N {
            (&self.ws, self.gamma_w)
        } else {
            debug_assert_eq!(g.n, HALF_SAMPLES);
            (&self.ws_half, self.gamma_w_half)
        }
    }

    /// 128 点の複素 FFT（順方向、e^{−j2πmk/128}、倍率なし）。基数 2 の時間間引き。
    fn fft128(&self, re: &mut [f32; FFT], im: &mut [f32; FFT]) {
        for k in 0..FFT {
            let r = self.bitrev[k] as usize;
            if r > k {
                re.swap(k, r);
                im.swap(k, r);
            }
        }
        let mut len = 2;
        while len <= FFT {
            let half = len / 2;
            let stride = FFT / len;
            for start in (0..FFT).step_by(len) {
                for k in 0..half {
                    let (wr, wi) = (self.fft_re[k * stride], self.fft_im[k * stride]);
                    let (a, b) = (start + k, start + k + half);
                    let tr = re[b] * wr - im[b] * wi;
                    let ti = re[b] * wi + im[b] * wr;
                    re[b] = re[a] - tr;
                    im[b] = im[a] - ti;
                    re[a] += tr;
                    im[a] += ti;
                }
            }
            len *= 2;
        }
    }

    /// 実数列 y(k)、k = 0..256 の DFT Y(m) = Σ y(k) e^{−j2πmk/256} の m = 0..=128（偶奇を実部・虚部に詰めた 128 点 FFT から組む）。
    fn rdft256(&self, y: &[f32; DFT]) -> ([f32; HALF_DFT + 1], [f32; HALF_DFT + 1]) {
        let mut zr = [0.0f32; FFT];
        let mut zi = [0.0f32; FFT];
        for k in 0..FFT {
            zr[k] = y[2 * k];
            zi[k] = y[2 * k + 1];
        }
        self.fft128(&mut zr, &mut zi);
        let mut re = [0.0f32; HALF_DFT + 1];
        let mut im = [0.0f32; HALF_DFT + 1];
        for m in 0..=HALF_DFT {
            // Z(m) と Z(128 − m)* から 偶数番の DFT E(m) と奇数番の DFT O(m) を分ける
            let (ar, ai) = (zr[m % FFT], zi[m % FFT]);
            let (br, bi) = (zr[(FFT - m) % FFT], -zi[(FFT - m) % FFT]);
            let (er, ei) = (0.5 * (ar + br), 0.5 * (ai + bi));
            // O = (Z(m) − Z(128 − m)*) / 2j
            let (or, oi) = (0.5 * (ai - bi), -0.5 * (ar - br));
            // Y(m) = E(m) + e^{−j2πm/256} O(m)
            let (wr, wi) = (self.split_re[m], self.split_im[m]);
            re[m] = er + (wr * or - wi * oi);
            im[m] = ei + (wr * oi + wi * or);
        }
        (re, im)
    }

    /// エルミート対称なスペクトル Y(m)（m = 0..=128 を与え、Y(0)・Y(128) の虚部は使わない）の逆 DFT
    /// y(k) = (1/256) Σ_{m=0}^{255} Y(m) e^{j2πmk/256}、k = 0..256。
    fn irdft256(&self, re: &[f32; HALF_DFT + 1], im: &[f32; HALF_DFT + 1]) -> [f32; DFT] {
        // Z(m) = E(m) + j O(m)、E(m) = (Y(m) + Y(128 − m)*)/2、O(m) = (Y(m) − Y(128 − m)*) e^{j2πm/256} / 2。
        // 逆 FFT は共役を取って順方向の FFT に通す（Z* を入れ、出力の共役を取る）
        let mut zr = [0.0f32; FFT];
        let mut zi = [0.0f32; FFT];
        for m in 0..FFT {
            let ai = if m == 0 { 0.0 } else { im[m] };
            let (ar, ai) = (re[m], ai);
            let k = HALF_DFT - m;
            let bi = if k == HALF_DFT { 0.0 } else { -im[k] };
            let (br, bi) = (re[k], bi);
            let (er, ei) = (0.5 * (ar + br), 0.5 * (ai + bi));
            let (dr, di) = (0.5 * (ar - br), 0.5 * (ai - bi));
            // e^{+j2πm/256} = split*
            let (wr, wi) = (self.split_re[m], -self.split_im[m]);
            let (or, oi) = (dr * wr - di * wi, dr * wi + di * wr);
            // Z = E + jO、その共役
            zr[m] = er - oi;
            zi[m] = -(ei + or);
        }
        self.fft128(&mut zr, &mut zi);
        let mut y = [0.0f32; DFT];
        // z(k) = conj(FFT(Z*))(k) / 128、y(2k) = Re z(k)、y(2k+1) = Im z(k)
        let s = 1.0 / FFT as f32;
        for k in 0..FFT {
            y[2 * k] = zr[k] * s;
            y[2 * k + 1] = -zi[k] * s;
        }
        y
    }
}

/// 有声の項を 1 本、貯める配列へ足す: acc(n) += amp · cos(θ(n))、θ(n) = θ(n0) + (n − n0)·Δθ、
/// n0 = `from_blk`·BLK から `to_blk`·BLK まで。`start` = e^{jθ(n0)}、`step` = e^{jΔθ}。
///
/// ブロックの中の e^{jkΔθ}（k = 0..BLK）は f64 の掛け算で作った表、ブロックの頭 e^{jθ} は f64 で
/// e^{jBLK·Δθ} を掛けて進める（1 フレームで高々 20 回なので振幅も位相もずれない）。
/// 余弦をサンプルごとに計算しない（BABA §11.3 の式はそのまま、計算の順序だけを変える）。
fn add_oscillator(
    acc: &mut [f32; ACC_LEN],
    from_blk: usize,
    to_blk: usize,
    amp: f32,
    start: C64,
    step: C64,
) {
    let mut rc = [0.0f32; BLK];
    let mut rs = [0.0f32; BLK];
    let mut r: C64 = (1.0, 0.0);
    for k in 0..BLK {
        rc[k] = amp * r.0 as f32;
        rs[k] = amp * r.1 as f32;
        r = cmul(r, step);
    }
    // ここで r = e^{jBLK·Δθ}
    let mut b = start;
    for blk in from_blk..to_blk {
        let (br, bi) = (b.0 as f32, b.1 as f32);
        let o = &mut acc[blk * BLK..(blk + 1) * BLK];
        for k in 0..BLK {
            o[k] += br * rc[k] - bi * rs[k];
        }
        b = cmul(b, r);
    }
}

/// 式 134〜138 の位相を 3 次で補間する高調波（l < 8 で ω0 の変化が小さいとき）の発振器。
/// θ(n + 1) − θ(n) が n の 1 次式なので、e^{jθ(n)} は e^{jΔθ(n)} を掛け、e^{jΔθ(n)} は定数 e^{j2a} を掛けて進める（f64）。
#[derive(Clone, Copy, Default)]
struct Chirp {
    /// e^{jθ(n)}
    z: C64,
    /// e^{j(θ(n + 1) − θ(n))}
    r: C64,
    /// e^{j(Δθ(n + 1) − Δθ(n))}
    c: C64,
    /// 振幅の両端 M̄l(−1)・M̄l(0)
    mp: f32,
    mc: f32,
}

/// MBE 合成器（BABA §11）。前フレームのパラメータ・位相・雑音列・無声音の重ね合わせの残りを持つ。
///
/// # 計算の仕方（速度のため。出力は素朴な実装と浮動小数点の丸めの範囲で一致する）
/// - 有声（式 131〜133）: 高調波ごとの余弦をサンプルごとには計算せず、複素の回転で進める（`add_oscillator`）。
///   前フレームの項と今のフレームの項は窓を掛ける前の値を別々の配列に貯め、最後に wS(n)・wS(n − N) を 1 回掛ける。
///   窓が 0 の範囲（前フレームの項の n ≥ 105、今のフレームの項の n ≤ 55）は計算しない。
/// - 式 134〜138: 位相の 2 階差分が定数なので 2 段の複素の漸化で進める（`Chirp`、f64）。
/// - 無声（式 118・125）: 256 点の DFT を、偶奇を詰めた 128 点の複素 FFT から組む（`Tables::rdft256`・`irdft256`）。
/// - 回転因子・窓・γw は表にして、`reset` でも作り直さない。
///
/// 試験（`tests` の `matches_the_reference_*`）が、式をそのまま書いた素朴な実装（サンプルごとの cos、素朴な DFT）と
/// 出力を突き合わせる。
///
/// 歩みは [`Synth::synthesize`]（160）と [`Synth::synthesize_halves`]・[`Synth::synthesize_half`]（80）で選ぶ。状態（前の値・位相・雑音列・
/// 無声の重ね合わせの残り）は歩みに依らない形で持つ（雑音列は時刻の関数で、今の（半）フレームの中心を n = 0 に置く）。
#[derive(Clone, Debug)]
pub struct Synth {
    /// ω̃0(−1)
    prev_w0: f32,
    /// L̃(−1)
    prev_l: usize,
    /// M̄l(−1)（l > L̃(−1) は 0。式 129）
    prev_m: [f32; MAX_L + 1],
    /// v̄l(−1)（l > L̃(−1) は無声）
    prev_v: [bool; MAX_L + 1],
    /// φl(−1)
    phi: [f32; MAX_L + 1],
    /// ψl(−1)
    psi: [f32; MAX_L + 1],
    /// 次に合成するフレームの u(n)、n = −105..=105（添字 n + 105）
    noise: [u32; NOISE_LEN],
    /// ũw(n, −1)、n = −128..=127（添字 n + 128）
    prev_uw: [f32; DFT],
    tab: Tables,
}

impl Default for Synth {
    fn default() -> Self {
        Self::new()
    }
}

impl Synth {
    /// 付属書 A の初期値: ω̃0(−1) = 0.02985π、L̃(−1) = 30、M̄l(−1) = 0、v̄k(−1) = 0（無声）、
    /// u(−105) = 3147、ũw(n, −1) = 0、φl(−1) = ψl(−1) = 0。
    pub fn new() -> Self {
        Self::with_tables(Tables::new())
    }

    fn with_tables(tab: Tables) -> Self {
        let mut noise = [0u32; NOISE_LEN];
        noise[0] = 3147;
        for i in 1..NOISE_LEN {
            noise[i] = noise_next(noise[i - 1]);
        }
        Self {
            prev_w0: 0.02985 * PI,
            prev_l: 30,
            prev_m: [0.0; MAX_L + 1],
            prev_v: [false; MAX_L + 1],
            phi: [0.0; MAX_L + 1],
            psi: [0.0; MAX_L + 1],
            noise,
            prev_uw: [0.0; DFT],
            tab,
        }
    }

    /// 付属書 A の初期値へ戻す（計算の表はそのまま使う）。
    pub fn reset(&mut self) {
        let tab = self.tab.clone();
        *self = Self::with_tables(tab);
    }

    /// 1 フレーム（160 サンプル）を合成する: s̃(n) = s̃uv(n) + s̃v(n)（式 142）。
    ///
    /// 公開の入口の防御（規格の外の入力。本実装の選択）:
    /// - `p.l` が `MAX_L` を超えるときは `MAX_L` までを使う。
    /// - ω̃0 か使う範囲の振幅 M̄l に有限でない値（NaN・∞）があるフレームは、そのフレームを無音として扱う
    ///   （ω̃0 = ω̃0(−1)、L̃ = L̃(−1)、全高調波が無声で振幅 0）。そのまま通すと式 139 の ψl が NaN になり、
    ///   以後のフレームの位相をずっと汚すため。
    /// - 無声成分の逆 DFT が有限でない（有限だが極端に大きな振幅の桁あふれ）ときは、そのフレームの無声成分を 0 にする
    ///   （重ね合わせの残り ũw(n, −1) へ持ち越さない）。
    pub fn synthesize(&mut self, p: &MbeParams) -> [f32; FRAME_SAMPLES] {
        let mut out = [0.0f32; N];
        self.step(p, &FULL, &mut out);
        out
    }

    /// 1 フレーム（160 サンプル）を前半・後半フレームの 2 組のパラメータで合成する（AMBE+ 4000 の前半・後半フレーム）。
    ///
    /// 歩み N = 80 の合成（[`Synth::synthesize_half`]）を 2 回: サンプル 0..80 は前の（半）フレームから `first` へ、
    /// 80..160 は `first` から `second` へ移る（BABA §11 の N = 160 の合成で、サンプル 0..160 が前のフレームから今のフレームへ移るのと同じ形）。
    /// 入口の防御は [`Synth::synthesize`] と同じで、半フレームごとに掛かる。
    pub fn synthesize_halves(
        &mut self,
        first: &MbeParams,
        second: &MbeParams,
    ) -> [f32; FRAME_SAMPLES] {
        let mut out = [0.0f32; N];
        let (a, b) = out.split_at_mut(HALF_SAMPLES);
        self.step(first, &HALF, a);
        self.step(second, &HALF, b);
        out
    }

    /// 半フレーム（80 サンプル）を合成する（歩み N = 80 の BABA §11。本実装の一般化）。
    ///
    /// 歩み N が替わるのは窓（[`synthesis_window_for`]）・γw（[`gamma_w_for`]）・式 126 の重ね合わせの範囲・
    /// 有声の式 131〜138 の N・式 139 の N/2・雑音列を進める量（80）だけで、式そのものは同じ。
    /// 1 本の流れでは歩みを混ぜない想定（AMBE+ 4000 は常に半フレーム、半速度は常に 160）。混ぜたときは、
    /// 重ね合わせ（式 126）と有声の窓に**今の歩みの窓**を使う: 有声は窓の和が 1 のまま、無声は前の ũw(n, −1)（前の歩みの窓で作った）を
    /// 今の窓で重ねるので、歩みが替わった 1 回だけ無声成分の大きさが揺れる（位相・雑音列・前のパラメータは続く）。
    pub fn synthesize_half(&mut self, p: &MbeParams) -> [f32; HALF_SAMPLES] {
        let mut out = [0.0f32; HALF_SAMPLES];
        self.step(p, &HALF, &mut out);
        out
    }

    /// 歩み `g.n` の 1 回の合成（式 117〜142）。`out` の長さは `g.n`。
    // 式の添字 l（1..=56）のまま書くため、添字のループの lint は外す
    #[allow(clippy::needless_range_loop)]
    fn step(&mut self, p: &MbeParams, g: &Geom, out: &mut [f32]) {
        let n_step = g.n;
        debug_assert_eq!(out.len(), n_step);
        let silent;
        let p = if p.w0.is_finite() && (1..=p.l.min(MAX_L)).all(|l| p.m[l].is_finite()) {
            p
        } else {
            let mut q = MbeParams::silence();
            q.kind = p.kind;
            q.w0 = self.prev_w0;
            q.l = self.prev_l;
            silent = q;
            &silent
        };
        let l_cur = p.l.min(MAX_L);
        let w0 = p.w0;
        let cur_m = |l: usize| if l <= l_cur { p.m[l] } else { 0.0 };
        let cur_v = |l: usize| l <= l_cur && p.voiced[l];
        let (ws, gw) = self.tab.window(g);

        // ── 無声成分（§11.2）──
        let mut cur_uw = self.unvoiced_spectrum_to_time(p, l_cur, g, ws, gw);
        if !cur_uw.iter().all(|v| v.is_finite()) {
            cur_uw = [0.0; DFT];
        }
        let at = |a: &[f32; DFT], n: i32| -> f32 {
            if (-(HALF_DFT as i32)..HALF_DFT as i32).contains(&n) {
                a[(n + HALF_DFT as i32) as usize]
            } else {
                0.0
            }
        };
        for (i, o) in out.iter_mut().enumerate() {
            // 式 126（重み付き重ね合わせ）。分母は 0 ≤ n < N で常に正（N = 160: n ≤ 55 は wS(n) = 1、n ≥ 105 は wS(n−N) = 1。
            // N = 80: n ≤ 15 と n ≥ 65）
            let n = i as i32;
            let (a, b) = (ws[i], ws[n_step - i]);
            *o = (a * at(&self.prev_uw, n) + b * at(&cur_uw, n - n_step as i32)) / (a * a + b * b);
        }

        // ── 位相の更新（式 139〜141）。有声成分の式 132〜137 が φl(0) を使うので先に求める ──
        let lmax = self.prev_l.max(l_cur);
        let half_n = n_step as f32 / 2.0;
        let mut psi = [0.0f32; MAX_L + 1];
        let mut phi = [0.0f32; MAX_L + 1];
        let luv = (1..=l_cur).filter(|&l| !p.voiced[l]).count() as f32;
        for l in 1..=MAX_L {
            // 式 139: L̃ や V/UV に依らず全 56 本を毎フレーム更新する
            psi[l] = wrap(self.psi[l] + wrap((self.prev_w0 + w0) * l as f32 * half_n));
            // 式 140。l > max(L̃(−1), L̃(0)) は規格が定めないので ψl(0) を置く（本実装の選択）
            phi[l] = if l <= l_cur / 4 || l > lmax || l_cur == 0 {
                psi[l]
            } else {
                // 式 141: ρl(0) = 2π/53125 · u(l) − π（u(l) は今の（半）フレームの雑音列）
                let rho =
                    TAU / 53125.0 * self.noise[(l as i32 + NOISE_CENTER) as usize] as f32 - PI;
                wrap(psi[l] + luv * rho / l_cur as f32)
            };
        }

        // ── 有声成分（§11.3、式 127〜138）──
        // 前フレームの項 Σ 2 M̄l(−1) cos(ω̃0(−1) n l + φl(−1)) と今のフレームの項 Σ 2 M̄l(0) cos(ω̃0(0) (n − N) l + φl(0)) を
        // 窓を掛ける前の値で貯め、最後に wS(n)・wS(n − N) を掛ける（式 131〜133）
        let w0p = self.prev_w0;
        let mut acc_prev = [0.0f32; ACC_LEN];
        let mut acc_cur = [0.0f32; ACC_LEN];
        // e^{jω̃0(−1) l}・e^{jω̃0(0) l}・e^{jω̃0(0) (n_cur − N) l}（n_cur = 今のフレームの項の最初のサンプル）を l の漸化で作る
        let n_cur = g.cur_first_blk * BLK;
        let (step_p1, step_c1) = (cis(w0p as f64), cis(w0 as f64));
        let off_c1 = cis(w0 as f64 * (n_cur as f64 - n_step as f64));
        let (mut step_p, mut step_c, mut off_c): (C64, C64, C64) =
            ((1.0, 0.0), (1.0, 0.0), (1.0, 0.0));
        let mut chirps = [Chirp::default(); 8];
        let mut n_chirps = 0;
        for l in 1..=lmax {
            step_p = cmul(step_p, step_p1);
            step_c = cmul(step_c, step_c1);
            off_c = cmul(off_c, off_c1);
            let (mp, vp) = (self.prev_m[l], self.prev_v[l]);
            let (mc, vc) = (cur_m(l), cur_v(l));
            let prev_term = |acc: &mut [f32; ACC_LEN]| {
                let start = cis(self.phi[l] as f64);
                add_oscillator(acc, 0, g.prev_blks, 2.0 * mp, start, step_p);
            };
            let cur_term = |acc: &mut [f32; ACC_LEN]| {
                let start = cmul(cis(phi[l] as f64), off_c);
                add_oscillator(acc, g.cur_first_blk, g.acc_blks, 2.0 * mc, start, step_c);
            };
            match (vp, vc) {
                // 式 130
                (false, false) => {}
                // 式 131
                (true, false) => prev_term(&mut acc_prev),
                // 式 132
                (false, true) => cur_term(&mut acc_cur),
                (true, true) => {
                    if l >= 8 || (w0 - w0p).abs() >= 0.1 * w0 {
                        // 式 133
                        prev_term(&mut acc_prev);
                        cur_term(&mut acc_cur);
                    } else {
                        // 式 134〜138（振幅は線形補間、位相は 3 次の補間）
                        // θ(n) = φl(−1) + (ω̃0(−1) l + Δω) n + (ω̃0(0) − ω̃0(−1)) l n² / (2N)
                        let lf = l as f32;
                        let dphi = phi[l] - self.phi[l] - wrap((w0p + w0) * lf * half_n);
                        let dw = (dphi - TAU * ((dphi + PI) / TAU).floor()) / n_step as f32;
                        let b1 = w0p as f64 * l as f64 + dw as f64;
                        let a2 = (w0 as f64 - w0p as f64) * l as f64 / (2.0 * n_step as f64);
                        chirps[n_chirps] = Chirp {
                            z: cis(self.phi[l] as f64),
                            r: cis(b1 + a2),
                            c: cis(2.0 * a2),
                            mp,
                            mc,
                        };
                        n_chirps += 1;
                    }
                }
            }
        }
        for (i, o) in out.iter_mut().enumerate() {
            *o += ws[i] * acc_prev[i] + ws[n_step - i] * acc_cur[i];
        }
        if n_chirps > 0 {
            let chirps = &mut chirps[..n_chirps];
            for (i, o) in out.iter_mut().enumerate() {
                let n = i as f32;
                let mut s = 0.0f32;
                for h in chirps.iter_mut() {
                    let a = h.mp + n / n_step as f32 * (h.mc - h.mp);
                    s += a * h.z.0 as f32;
                    h.z = cmul(h.z, h.r);
                    h.r = cmul(h.r, h.c);
                }
                *o += 2.0 * s;
            }
        }

        // ── 状態を次の（半）フレームへ ──
        self.prev_w0 = w0;
        self.prev_l = l_cur;
        for l in 1..=MAX_L {
            self.prev_m[l] = cur_m(l);
            self.prev_v[l] = cur_v(l);
        }
        self.phi = phi;
        self.psi = psi;
        self.prev_uw = cur_uw;
        // 雑音列を歩みの分だけ進める（§11.2）: 新しい u(n) = 古い u(n + N)（雑音列は時刻の関数で、中心を次の（半）フレームへ移す）
        self.noise.copy_within(n_step.., 0);
        for i in NOISE_LEN - n_step..NOISE_LEN {
            self.noise[i] = noise_next(self.noise[i - 1]);
        }
    }

    /// 式 118〜125: 窓を掛けた雑音の DFT を無声の帯だけ γw·M̄l の RMS に揃え、逆 DFT した ũw(n, 0)（n = −128..=127）。
    /// `ws`・`gw` は歩み `g` の窓と γw。
    // `!(x > 0.0)` は NaN も弾くための書き方（下の注記）
    #[allow(clippy::neg_cmp_op_on_partial_ord)]
    fn unvoiced_spectrum_to_time(
        &self,
        p: &MbeParams,
        l_cur: usize,
        g: &Geom,
        ws: &[f32],
        gw: f32,
    ) -> [f32; DFT] {
        let mut out = [0.0f32; DFT];
        // 否定の比較は NaN も弾くため
        if l_cur == 0 || !(p.w0 > 0.0) {
            return out;
        }
        // 帯の端 ⌈ãl⌉・⌈b̃l⌉（式 122・123）。|m| の範囲 0..=128 に収める
        let edge = |x: f32| -> usize {
            (x * DFT as f32 / TAU * p.w0)
                .ceil()
                .clamp(0.0, HALF_DFT as f32) as usize
        };
        if (1..=l_cur).all(|l| p.voiced[l]) {
            return out;
        }

        // 式 118: Uw(m)、m = 0..=128。u(n) は平均を引いた値（`NOISE_MEAN`）（実数列なので Uw(−m) = Uw(m)* — 正の側だけで足りる）。
        // n = −(S/2 + 24)..=S/2 + 24 を 256 点の周期の添字 n mod 256 に置いて実 DFT に通す
        let mut y = [0.0f32; DFT];
        for n in -g.ws_half + 1..g.ws_half {
            // 平均を引いてから窓を掛ける（`NOISE_MEAN`、§11.2「平均は任意」）
            let x = (self.noise[(n + NOISE_CENTER) as usize] as f32 - NOISE_MEAN)
                * ws[n.unsigned_abs() as usize];
            y[n.rem_euclid(DFT as i32) as usize] = x;
        }
        let (re, im) = self.tab.rdft256(&y);

        // 式 119・120・124: 有声の帯と帯の外（|m| < ⌈ã1⌉、⌈b̃L⌉ ≤ |m|）は 0、無声の帯は RMS を γw·M̄l へ
        let mut ur = [0.0f32; HALF_DFT + 1];
        let mut ui = [0.0f32; HALF_DFT + 1];
        for l in 1..=l_cur {
            if p.voiced[l] {
                continue;
            }
            let (a, b) = (edge(l as f32 - 0.5), edge(l as f32 + 0.5));
            if a >= b {
                continue;
            }
            let e: f32 =
                (a..b).map(|m| re[m] * re[m] + im[m] * im[m]).sum::<f32>() / (b - a) as f32;
            // 0 と NaN（雑音の帯が全部 0 の想定外）は飛ばす
            if !(e > 0.0) {
                continue;
            }
            let g = gw * p.m[l] / e.sqrt();
            for m in a..b {
                ur[m] = g * re[m];
                ui[m] = g * im[m];
            }
        }
        // m = ±128 は帯の外（⌈b̃L⌉ ≤ 128）なので 0 のまま
        ur[HALF_DFT] = 0.0;
        ui[HALF_DFT] = 0.0;

        // 式 125: ũw(n) = (1/256) Σ Ũw(m) e^{j2πmn/256}。Ũw はエルミート対称なので実数部だけ残る（Ũw(0) の虚部は使わない）
        let y = self.tab.irdft256(&ur, &ui);
        for (idx, o) in out.iter_mut().enumerate() {
            let n = idx as i32 - HALF_DFT as i32;
            *o = y[n.rem_euclid(DFT as i32) as usize];
        }
        out
    }
}

/// s̃(n) を 16 bit PCM へ（BABA §4: 倍率 1）。四捨五入し、範囲外は飽和させる（折り返さない）。NaN は 0。
pub fn to_pcm(x: &[f32; FRAME_SAMPLES]) -> [i16; FRAME_SAMPLES] {
    let mut out = [0i16; FRAME_SAMPLES];
    for (o, &v) in out.iter_mut().zip(x.iter()) {
        // `as` は飽和し NaN を 0 にする（Rust の f32 → i16 の規定）
        *o = v.round() as i16;
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    /// 速度のために書き換える前の合成器（式をそのまま書いた素朴な実装: サンプルごとの cos、素朴な DFT）。
    /// `Synth` の出力をこれと突き合わせる。
    #[allow(
        dead_code,
        clippy::needless_range_loop,
        clippy::neg_cmp_op_on_partial_ord
    )]
    mod reference {
        use super::{gamma_w, synthesis_window};
        use crate::types::{FRAME_SAMPLES, MAX_L, MbeParams};
        use core::f32::consts::PI;

        const N: usize = FRAME_SAMPLES;
        const TAU: f32 = 2.0 * PI;
        /// 合成窓 wS(n) が 0 でない範囲の端（付属書 I: n = −105..=105、両端は 0）。
        const WS_HALF: i32 = 105;
        /// 雑音列 u(n) を持つ範囲 n = −105..=105（§11.2: 窓の長さ分。ρl(0) の u(l)、l ≤ 56 もこの範囲に入る）。
        const NOISE_LEN: usize = (2 * WS_HALF + 1) as usize;
        /// 式 118・125 の DFT 長。
        const DFT: usize = 256;
        const HALF_DFT: usize = DFT / 2;

        /// 式 117 の生成式の列の平均。周期は全 53125 値（Hull–Dobell の条件を満たす）で、平均は (53125 − 1)/2 = 26562。
        ///
        /// §11.2（PDF 74 ページ = 印刷 58 ページ）は「この雑音列の平均は任意でよい」と定めるので、
        /// 式 118 で窓を掛ける前にこの値を引いた列（平均 ≈ 0）を使う。引かないと合成窓の主葉が第 1 帯へ DC を漏らし、
        /// 低いピッチで第 1 高調波が無声のフレームに 100Hz 未満の成分が出る（式 120 の正規化で帯の中身が DC の漏れになる）。
        /// 式 141 の ρl(0) は u(l) そのもの（0..53125 の値の一様分布を [−π, π) へ写す式）なので、平均を引かない値を使う。
        const NOISE_MEAN: f32 = 26562.0;

        /// 式 117 の雑音列の次の値: u(n+1) = (171·u(n) + 11213) mod 53125。
        fn noise_next(u: u32) -> u32 {
            (171 * u + 11213) % 53125
        }

        /// 位相を [0, 2π) へ畳む（cos の値は変わらない。f32 の桁落ちを防ぐ）。
        fn wrap(x: f32) -> f32 {
            x.rem_euclid(TAU)
        }

        /// MBE 合成器（BABA §11）。前フレームのパラメータ・位相・雑音列・無声音の重ね合わせの残りを持つ。
        pub struct RefSynth {
            /// ω̃0(−1)
            prev_w0: f32,
            /// L̃(−1)
            prev_l: usize,
            /// M̄l(−1)（l > L̃(−1) は 0。式 129）
            prev_m: [f32; MAX_L + 1],
            /// v̄l(−1)（l > L̃(−1) は無声）
            prev_v: [bool; MAX_L + 1],
            /// φl(−1)
            phi: [f32; MAX_L + 1],
            /// ψl(−1)
            psi: [f32; MAX_L + 1],
            /// 次に合成するフレームの u(n)、n = −105..=105（添字 n + 105）
            noise: [u32; NOISE_LEN],
            /// ũw(n, −1)、n = −128..=127（添字 n + 128）
            prev_uw: [f32; DFT],
            /// cos(2πk/256)・sin(2πk/256)
            cos_tab: [f32; DFT],
            sin_tab: [f32; DFT],
        }

        impl RefSynth {
            /// 付属書 A の初期値: ω̃0(−1) = 0.02985π、L̃(−1) = 30、M̄l(−1) = 0、v̄k(−1) = 0（無声）、
            /// u(−105) = 3147、ũw(n, −1) = 0、φl(−1) = ψl(−1) = 0。
            pub fn new() -> Self {
                let mut noise = [0u32; NOISE_LEN];
                noise[0] = 3147;
                for i in 1..NOISE_LEN {
                    noise[i] = noise_next(noise[i - 1]);
                }
                let mut cos_tab = [0.0f32; DFT];
                let mut sin_tab = [0.0f32; DFT];
                for k in 0..DFT {
                    let a = TAU * k as f32 / DFT as f32;
                    cos_tab[k] = a.cos();
                    sin_tab[k] = a.sin();
                }
                Self {
                    prev_w0: 0.02985 * PI,
                    prev_l: 30,
                    prev_m: [0.0; MAX_L + 1],
                    prev_v: [false; MAX_L + 1],
                    phi: [0.0; MAX_L + 1],
                    psi: [0.0; MAX_L + 1],
                    noise,
                    prev_uw: [0.0; DFT],
                    cos_tab,
                    sin_tab,
                }
            }

            /// 1 フレーム（160 サンプル）を合成する: s̃(n) = s̃uv(n) + s̃v(n)（式 142）。
            ///
            /// 公開の入口の防御（規格の外の入力。本実装の選択）:
            /// - `p.l` が `MAX_L` を超えるときは `MAX_L` までを使う。
            /// - ω̃0 か使う範囲の振幅 M̄l に有限でない値（NaN・∞）があるフレームは、そのフレームを無音として扱う
            ///   （ω̃0 = ω̃0(−1)、L̃ = L̃(−1)、全高調波が無声で振幅 0）。そのまま通すと式 139 の ψl が NaN になり、
            ///   以後のフレームの位相をずっと汚すため。
            /// - 無声成分の逆 DFT が有限でない（有限だが極端に大きな振幅の桁あふれ）ときは、そのフレームの無声成分を 0 にする
            ///   （重ね合わせの残り ũw(n, −1) へ持ち越さない）。
            pub fn synthesize(&mut self, p: &MbeParams) -> [f32; FRAME_SAMPLES] {
                let silent;
                let p = if p.w0.is_finite() && (1..=p.l.min(MAX_L)).all(|l| p.m[l].is_finite()) {
                    p
                } else {
                    let mut q = MbeParams::silence();
                    q.kind = p.kind;
                    q.w0 = self.prev_w0;
                    q.l = self.prev_l;
                    silent = q;
                    &silent
                };
                let l_cur = p.l.min(MAX_L);
                let w0 = p.w0;
                let cur_m = |l: usize| if l <= l_cur { p.m[l] } else { 0.0 };
                let cur_v = |l: usize| l <= l_cur && p.voiced[l];

                // ── 無声成分（§11.2）──
                let mut cur_uw = self.unvoiced_spectrum_to_time(p, l_cur);
                if !cur_uw.iter().all(|v| v.is_finite()) {
                    cur_uw = [0.0; DFT];
                }
                let mut out = [0.0f32; N];
                let at = |a: &[f32; DFT], n: i32| -> f32 {
                    if (-(HALF_DFT as i32)..HALF_DFT as i32).contains(&n) {
                        a[(n + HALF_DFT as i32) as usize]
                    } else {
                        0.0
                    }
                };
                for (i, o) in out.iter_mut().enumerate() {
                    // 式 126（重み付き重ね合わせ）。分母は 0 ≤ n < 160 で常に正（n ≤ 55 は wS(n) = 1、n ≥ 105 は wS(n−N) = 1）
                    let n = i as i32;
                    let (a, b) = (synthesis_window(n), synthesis_window(n - N as i32));
                    *o = (a * at(&self.prev_uw, n) + b * at(&cur_uw, n - N as i32))
                        / (a * a + b * b);
                }

                // ── 位相の更新（式 139〜141）。有声成分の式 132〜137 が φl(0) を使うので先に求める ──
                let lmax = self.prev_l.max(l_cur);
                let half_n = N as f32 / 2.0;
                let mut psi = [0.0f32; MAX_L + 1];
                let mut phi = [0.0f32; MAX_L + 1];
                let luv = (1..=l_cur).filter(|&l| !p.voiced[l]).count() as f32;
                for l in 1..=MAX_L {
                    // 式 139: L̃ や V/UV に依らず全 56 本を毎フレーム更新する
                    psi[l] = wrap(self.psi[l] + wrap((self.prev_w0 + w0) * l as f32 * half_n));
                    // 式 140。l > max(L̃(−1), L̃(0)) は規格が定めないので ψl(0) を置く（本実装の選択）
                    phi[l] = if l <= l_cur / 4 || l > lmax || l_cur == 0 {
                        psi[l]
                    } else {
                        // 式 141: ρl(0) = 2π/53125 · u(l) − π（u(l) は今のフレームの雑音列）
                        let rho =
                            TAU / 53125.0 * self.noise[(l as i32 + WS_HALF) as usize] as f32 - PI;
                        wrap(psi[l] + luv * rho / l_cur as f32)
                    };
                }

                // ── 有声成分（§11.3、式 127〜138）──
                let w0p = self.prev_w0;
                for l in 1..=lmax {
                    let (mp, vp) = (self.prev_m[l], self.prev_v[l]);
                    let (mc, vc) = (cur_m(l), cur_v(l));
                    let lf = l as f32;
                    match (vp, vc) {
                        // 式 130
                        (false, false) => {}
                        // 式 131
                        (true, false) => {
                            for (i, o) in out.iter_mut().enumerate() {
                                let n = i as i32;
                                *o += 2.0
                                    * synthesis_window(n)
                                    * mp
                                    * (wrap(w0p * n as f32 * lf) + self.phi[l]).cos();
                            }
                        }
                        // 式 132
                        (false, true) => {
                            for (i, o) in out.iter_mut().enumerate() {
                                let n = i as i32 - N as i32;
                                *o += 2.0
                                    * synthesis_window(n)
                                    * mc
                                    * (wrap(w0 * n as f32 * lf) + phi[l]).cos();
                            }
                        }
                        (true, true) => {
                            if l >= 8 || (w0 - w0p).abs() >= 0.1 * w0 {
                                // 式 133
                                for (i, o) in out.iter_mut().enumerate() {
                                    let n = i as i32;
                                    let m = n - N as i32;
                                    *o += 2.0
                                        * (synthesis_window(n)
                                            * mp
                                            * (wrap(w0p * n as f32 * lf) + self.phi[l]).cos()
                                            + synthesis_window(m)
                                                * mc
                                                * (wrap(w0 * m as f32 * lf) + phi[l]).cos());
                                }
                            } else {
                                // 式 134〜138（振幅は線形補間、位相は 3 次の補間）
                                let dphi = phi[l] - self.phi[l] - wrap((w0p + w0) * lf * half_n);
                                let dw = (dphi - TAU * ((dphi + PI) / TAU).floor()) / N as f32;
                                for (i, o) in out.iter_mut().enumerate() {
                                    let n = i as f32;
                                    let a = mp + n / N as f32 * (mc - mp);
                                    let theta = self.phi[l]
                                        + (w0p * lf + dw) * n
                                        + (w0 - w0p) * lf * n * n / (2.0 * N as f32);
                                    *o += 2.0 * a * theta.cos();
                                }
                            }
                        }
                    }
                }

                // ── 状態を次のフレームへ ──
                self.prev_w0 = w0;
                self.prev_l = l_cur;
                for l in 1..=MAX_L {
                    self.prev_m[l] = cur_m(l);
                    self.prev_v[l] = cur_v(l);
                }
                self.phi = phi;
                self.psi = psi;
                self.prev_uw = cur_uw;
                // 雑音列を 160 サンプル進める（§11.2）: 新しい u(n) = 古い u(n + 160)
                self.noise.copy_within(N.., 0);
                for i in NOISE_LEN - N..NOISE_LEN {
                    self.noise[i] = noise_next(self.noise[i - 1]);
                }
                out
            }

            /// 式 118〜125: 窓を掛けた雑音の DFT を無声の帯だけ γw·M̄l の RMS に揃え、逆 DFT した ũw(n, 0)（n = −128..=127）。
            fn unvoiced_spectrum_to_time(&self, p: &MbeParams, l_cur: usize) -> [f32; DFT] {
                let mut out = [0.0f32; DFT];
                // 否定の比較は NaN も弾くため
                if l_cur == 0 || !(p.w0 > 0.0) {
                    return out;
                }
                // 帯の端 ⌈ãl⌉・⌈b̃l⌉（式 122・123）。|m| の範囲 0..=128 に収める
                let edge = |x: f32| -> usize {
                    (x * DFT as f32 / TAU * p.w0)
                        .ceil()
                        .clamp(0.0, HALF_DFT as f32) as usize
                };
                if (1..=l_cur).all(|l| p.voiced[l]) {
                    return out;
                }

                // 式 118: Uw(m)、m = 0..=128。u(n) は平均を引いた値（`NOISE_MEAN`）（実数列なので Uw(−m) = Uw(m)* — 正の側だけで足りる）
                let mut re = [0.0f32; HALF_DFT + 1];
                let mut im = [0.0f32; HALF_DFT + 1];
                for (m, (r, i)) in re.iter_mut().zip(im.iter_mut()).enumerate() {
                    let (mut sr, mut si) = (0.0f32, 0.0f32);
                    for n in -WS_HALF + 1..WS_HALF {
                        // 平均を引いてから窓を掛ける（`NOISE_MEAN`、§11.2「平均は任意」）
                        let x = (self.noise[(n + WS_HALF) as usize] as f32 - NOISE_MEAN)
                            * synthesis_window(n);
                        let k = (m as i32 * n).rem_euclid(DFT as i32) as usize;
                        sr += x * self.cos_tab[k];
                        si -= x * self.sin_tab[k];
                    }
                    *r = sr;
                    *i = si;
                }

                // 式 119・120・124: 有声の帯と帯の外（|m| < ⌈ã1⌉、⌈b̃L⌉ ≤ |m|）は 0、無声の帯は RMS を γw·M̄l へ
                let gw = gamma_w();
                let mut ur = [0.0f32; HALF_DFT + 1];
                let mut ui = [0.0f32; HALF_DFT + 1];
                for l in 1..=l_cur {
                    if p.voiced[l] {
                        continue;
                    }
                    let (a, b) = (edge(l as f32 - 0.5), edge(l as f32 + 0.5));
                    if a >= b {
                        continue;
                    }
                    let e: f32 =
                        (a..b).map(|m| re[m] * re[m] + im[m] * im[m]).sum::<f32>() / (b - a) as f32;
                    // 0 と NaN（雑音の帯が全部 0 の想定外）は飛ばす
                    if !(e > 0.0) {
                        continue;
                    }
                    let g = gw * p.m[l] / e.sqrt();
                    for m in a..b {
                        ur[m] = g * re[m];
                        ui[m] = g * im[m];
                    }
                }
                // m = ±128 は帯の外（⌈b̃L⌉ ≤ 128）なので 0 のまま
                ur[HALF_DFT] = 0.0;
                ui[HALF_DFT] = 0.0;

                // 式 125: ũw(n) = (1/256) Σ Ũw(m) e^{j2πmn/256}。Ũw はエルミート対称なので実数部だけ残る
                for (idx, o) in out.iter_mut().enumerate() {
                    let n = idx as i32 - HALF_DFT as i32;
                    let mut s = ur[0];
                    for m in 1..HALF_DFT {
                        let k = (m as i32 * n).rem_euclid(DFT as i32) as usize;
                        s += 2.0 * (ur[m] * self.cos_tab[k] - ui[m] * self.sin_tab[k]);
                    }
                    *o = s / DFT as f32;
                }
                out
            }
        }
    }

    /// 出力の差の集計（f32 の最大差、i16 の最大差、差の RMS / 参照の RMS）。
    #[derive(Default, Debug)]
    struct Diff {
        max_f32: f32,
        max_i16: i32,
        sq_diff: f64,
        sq_ref: f64,
        frames: usize,
    }

    impl Diff {
        fn add(&mut self, a: &[f32; N], b: &[f32; N]) {
            let (pa, pb) = (to_pcm(a), to_pcm(b));
            for i in 0..N {
                let d = (a[i] - b[i]).abs();
                assert!(d.is_finite(), "有限でない差 {} {}", a[i], b[i]);
                self.max_f32 = self.max_f32.max(d);
                self.max_i16 = self.max_i16.max((pa[i] as i32 - pb[i] as i32).abs());
                self.sq_diff += (d as f64).powi(2);
                self.sq_ref += (b[i] as f64).powi(2);
            }
            self.frames += 1;
        }
        fn rel_rms(&self) -> f64 {
            (self.sq_diff / self.sq_ref.max(1e-30)).sqrt()
        }
    }

    /// 合格線: i16 で 1 LSB（四捨五入の境目をまたぐ分）、差の RMS は参照の 1e-5 以下。測定（2026-11-21）は下の各試験の注記で、
    /// 線は測定を見て決めた（RMS 比は測定の約 3 倍の余裕）。
    /// f32 の差の大きさは、参照の側が f32 で計算する位相 ω0·n·l の丸め（|ω0 n l| が数百 rad で 1 ulp ≈ 3e-5 rad、
    /// 振幅 2·M̄l が 10⁴ 級なら 0.5 前後）と同じ桁という見積もり（回転の漸化の側は f64 で進めるのでそれより小さい）。
    const MAX_I16_DIFF: i32 = 1;
    const MAX_REL_RMS: f64 = 1e-5;

    fn check(name: &str, d: &Diff) {
        eprintln!(
            "{name}: {} フレーム、f32 の最大差 {:.3e}、i16 の最大差 {} LSB、差の RMS / 参照の RMS {:.3e}",
            d.frames,
            d.max_f32,
            d.max_i16,
            d.rel_rms()
        );
        assert!(d.frames > 0);
        assert!(
            d.max_i16 <= MAX_I16_DIFF,
            "{name}: i16 の最大差 {}",
            d.max_i16
        );
        assert!(
            d.rel_rms() <= MAX_REL_RMS,
            "{name}: 差の RMS 比 {}",
            d.rel_rms()
        );
    }

    /// xorshift32
    struct Rng(u32);
    impl Rng {
        fn next(&mut self) -> u32 {
            let mut s = self.0;
            s ^= s << 13;
            s ^= s >> 17;
            s ^= s << 5;
            self.0 = s;
            s
        }
        fn unit(&mut self) -> f32 {
            self.next() as f32 / u32::MAX as f32
        }
    }

    /// 乱数のパラメータ列: ω0 は半速度の範囲（周期 19.875〜123.125 サンプル）、ゆっくり動くフレーム（式 134〜138 の経路）と
    /// 跳ぶフレーム（式 133）、L の増減、有声/無声の混在、振幅は 10⁻²〜10⁴ の対数一様、全部有声・全部無声・無音も混ぜる。
    /// 測定（2026-11-21）: 2000 フレーム、f32 の最大差 0.55、i16 の最大差 1 LSB、差の RMS / 参照の RMS 2.2e-6。
    #[test]
    fn matches_the_reference_on_random_parameters() {
        let mut rng = Rng(0x1234_5678);
        let (mut fast, mut slow) = (Synth::new(), reference::RefSynth::new());
        let mut d = Diff::default();
        let mut period = 60.0f32;
        for frame in 0..2000 {
            if rng.unit() < 0.2 {
                period = 19.875 + rng.unit() * (123.125 - 19.875);
            } else {
                period = (period * (1.0 + 0.04 * (rng.unit() - 0.5))).clamp(19.875, 123.125);
            }
            let mut p = MbeParams::silence();
            p.kind = crate::types::ParamKind::Voice;
            p.w0 = TAU / period;
            p.l = ((0.9254 * PI / p.w0 + 0.25).floor() as usize).clamp(1, MAX_L);
            let mode = rng.next() % 8;
            for l in 1..=p.l {
                p.voiced[l] = match mode {
                    0 => true,
                    1 => false,
                    _ => rng.unit() < 0.6,
                };
                p.m[l] = if mode == 2 && frame % 3 == 0 {
                    0.0
                } else {
                    10f32.powf(-2.0 + 6.0 * rng.unit())
                };
            }
            d.add(&fast.synthesize(&p), &slow.synthesize(&p));
        }
        check("乱数のパラメータ", &d);
    }

    /// `wrap` が `rem_euclid(TAU)` とビット単位で一致する（境目の 2π の倍数の前後と、乱数の f32 全般）。
    #[test]
    fn wrap_is_bit_identical_to_rem_euclid() {
        let check = |x: f32| {
            assert_eq!(
                wrap(x).to_bits(),
                x.rem_euclid(TAU).to_bits(),
                "x = {x:e}（{:#x}）",
                x.to_bits()
            );
        };
        for k in -2000i32..=2000 {
            let c = k as f32 * TAU;
            let mut x = c;
            // 2π の倍数の前後 64 ulp
            for _ in 0..64 {
                x = f32::from_bits(x.to_bits().wrapping_sub(1));
            }
            for _ in 0..128 {
                check(x);
                x = f32::from_bits(x.to_bits().wrapping_add(1));
                if x.is_nan() {
                    break;
                }
            }
            check(c);
            check(-c);
        }
        let mut rng = Rng(9);
        for _ in 0..2_000_000 {
            // |x| < 2^24 の範囲の任意のビット列（位相の大きさを大きく超える）
            let x = f32::from_bits(rng.next() & 0xcbff_ffff);
            if x.is_finite() {
                check(x);
            }
        }
        for x in [
            0.0f32,
            -0.0,
            TAU,
            -TAU,
            PI,
            -PI,
            f32::MIN_POSITIVE,
            -f32::MIN_POSITIVE,
            1e-30,
            -1e-30,
        ] {
            check(x);
        }
    }

    /// 256 点の実 DFT と逆 DFT が素朴な DFT と一致する。
    #[test]
    fn real_dft_matches_the_naive_dft() {
        let tab = Tables::new();
        let mut rng = Rng(77);
        let mut y = [0.0f32; DFT];
        for v in y.iter_mut() {
            *v = rng.unit() * 2.0 - 1.0;
        }
        let (re, im) = tab.rdft256(&y);
        let mut err = 0.0f64;
        for m in 0..=HALF_DFT {
            let (mut sr, mut si) = (0.0f64, 0.0f64);
            for (k, &v) in y.iter().enumerate() {
                let a = -core::f64::consts::TAU * (m * k) as f64 / DFT as f64;
                sr += v as f64 * a.cos();
                si += v as f64 * a.sin();
            }
            err = err
                .max((re[m] as f64 - sr).abs())
                .max((im[m] as f64 - si).abs());
        }
        assert!(err < 1e-4, "順方向の最大誤差 {err}");
        // 逆: 順方向の結果（Y(0)・Y(128) の虚部は 0）から元の列へ戻る
        let back = tab.irdft256(&re, &im);
        let e = y
            .iter()
            .zip(&back)
            .map(|(a, b)| (a - b).abs())
            .fold(0.0f32, f32::max);
        assert!(e < 1e-5, "往復の最大誤差 {e}");
    }
}
