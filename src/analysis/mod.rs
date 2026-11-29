//! MBE 音声分析（BABA §5）。PCM（8kHz・16bit、20ms ごと 160 サンプル）→ 基本周波数 ω̂0・高調波の本数 L̂・
//! 帯ごとの有声/無声 v̂k・スペクトル振幅 M̂l。全速度（IMBE）と半速度（AMBE+2）の符号器が共有する
//! （BABA-1 §4 の冒頭: 半速度の分析は BABA の第 5 章に従う）。
//!
//! # 手順（式番号は TIA-102.BABA、PDF の版面で読んだ。印刷ページ = PDF ページ − 16）
//! 1. 高域通過 H(z) = (1 − z⁻¹)/(1 − .99 z⁻¹)（式 3、印刷 9 ページ）→ s(n)。
//! 2. 初期ピッチ推定（§5.1.1〜5.1.4、印刷 12〜16 ページ）: 低域通過 sLPF(n)（式 9、付属書 D）に wI(n)（付属書 B）を掛け、
//!    P ∈ {21, 21.5, …, 122} の 203 点で誤差関数 E(P)（式 5〜8）。後ろ向きの追跡（式 10〜12、P̂B と CEB）、
//!    前向きの追跡（式 13〜17、CEF(P0) と P̂0、約数の検査 式 18〜20 で P̂F）、比べて P̂I（式 21〜23）。
//!    前向きの追跡に 2 フレーム先（40ms）の E(P) が要るので、分析するフレームは入力より遅れる（[`LOOKAHEAD`]）。
//! 3. ピッチの精密化（§5.1.5、印刷 16〜18 ページ）: P̂I ± {1/8, 3/8, 5/8, 7/8, 9/8} の 10 候補で ER(ω0)（式 24〜30）を最小にする ω̂0。
//!    Sw(m) は s(n)·wR(n)（付属書 C）の 256 点 DFT、WR(k) は wR(n) の 16384 点 DFT。L̂（式 31）。
//! 4. 有声/無声（§5.2、印刷 18〜20 ページ）: 帯ごとの Dk（式 35・36）と閾値 Θξ(k, ω̂0)（式 37〜42、ξmax の更新）。
//! 5. スペクトル振幅（§5.3、印刷 21〜22 ページ）: 有声の帯は式 43、無声の帯は式 44。
//!
//! # 規格の誤植・曖昧さと本実装の読み（`PROVENANCE.md` 第 3 期 課題 E に同じ記述）
//! - 式 24 の ER の和の下端は印刷どおり m = 50（約 1.56kHz）から。上端は ⌊⌊.9254π/ω0 − .5⌋·256ω0/2π⌋（128 で頭打ち）。
//! - 式 36 の分母の |Sw(ω)|² は |Sw(m)|²（他の式と同じ添字）と読む。
//! - 付属書 D の抜いたテキストでは n = −1 の負号が落ちている（係数は対称なので影響なし）。
//! - E(P) の分母が 0（入力が無音）のときの E(P) は規格に無い。周期性の証拠が無いので E(P) = 1 とする（本実装の選択）。
//!   Dk の分母が 0 のときは Dk = 1（無声）とする（同）。
//! - 式 18・19 の比 CEF(P̂0/n)/CEF(P̂0) は、CEF(P̂0) = 0 で割らないよう CEF(P̂0/n) ≤ 1.7·CEF(P̂0) の形で比べる。
//! - 約数 P̂0/n を集合の最も近い要素へ寄せるとき、ちょうど中間（.25 の端数）は大きい方へ丸める（規格に無い。本実装の選択）。
//! - 式 37 の v̂k(−1) は前フレームの k 番目の帯の判定。前フレームの K̂ が k より小さければ 0 とみなす。
//! - 初期値は付属書 A: P̂−1 = P̂−2 = 100、E−1 = E−2 = 0、ξmax = 100000、v̂k(−1) = 0。

pub mod window;

use crate::types::{MAX_L, MbeParams, ParamKind};
use std::sync::OnceLock;
use window::{HLPF, HighPass, LPF_HALF, WI_HALF, WR_HALF};

const PI: f64 = core::f64::consts::PI;
const TAU: f64 = 2.0 * PI;

/// 1 フレームのサンプル数。
pub const FRAME: usize = 160;
/// 初期ピッチの候補の数（{21, 21.5, …, 122}）。
pub const PITCH_COUNT: usize = 203;
/// 帯の数 K̂ の上限（式 34）。
pub const MAX_K: usize = 12;
/// 分析するフレームの中心は、最後に入れたサンプルの 480 サンプル前（前向きの追跡に 2 フレーム先の E(P) が要る:
/// 2 フレーム先の中心 +320 から wI の半幅 150 と hLPF の半幅 10 を足して 480）。
pub const LOOKAHEAD: usize = 2 * FRAME + WI_HALF + LPF_HALF;
/// 入力の保持（分析するフレームの中心 − wR の半幅 から 最新まで）。
const BUF: usize = 4 * FRAME;
/// 分析するフレームの中心の `buf` の添字。
const CENTER: usize = BUF - 1 - LOOKAHEAD;
/// E(P) を新しく計算するフレーム（2 フレーム先）の中心の `buf` の添字。
const NEWEST: usize = CENTER + 2 * FRAME;
/// 16384 点 DFT の添字の範囲（式 30: −8191..=8192）の正の側。
const WR_DFT_HALF: usize = 8192;

/// 候補のピッチ P_i = 21 + i/2。
pub fn pitch_of(i: usize) -> f64 {
    21.0 + 0.5 * i as f64
}

/// 式 31: L̂ = ⌊.9254 ⌊π/ω̂0 + .25⌋⌋（9..=56 に収める）。
pub fn harmonics_of(w0: f64) -> usize {
    let n = (PI / w0 + 0.25).floor();
    ((0.9254 * n).floor() as usize).clamp(9, MAX_L)
}

/// 式 34: K̂ = ⌊(L̂ + 2)/3⌋（L̂ ≤ 36）、12（それ以外）。
#[allow(clippy::manual_div_ceil)] // 規格の書き方のまま
pub fn bands_of(l: usize) -> usize {
    if l <= 36 { (l + 2) / 3 } else { MAX_K }
}

/// 高調波 l の属する帯（式 34 の帯の作り: 帯 k は高調波 3k−2..3k、最後の帯は残り全部）。
#[allow(clippy::manual_div_ceil)]
pub fn band_of(l: usize, k_count: usize) -> usize {
    ((l + 2) / 3).min(k_count)
}

struct Tables {
    /// wI²(n)、添字 n + 150
    wi2: Vec<f32>,
    /// Σ wI⁴
    sum_wi4: f64,
    /// wR(n)、添字 n + 110
    wr: Vec<f32>,
    /// Σ wR(n)（式 44）
    sum_wr: f64,
    /// WR(k)、k = 0..=8192（wR は実の対称な列なので WR(−k) = WR(k)、実数。式 30）
    wr_dft: Vec<f32>,
    /// cos/sin(2πk/256)、k = 0..256
    cos256: Vec<f64>,
    sin256: Vec<f64>,
}

fn tables() -> &'static Tables {
    static T: OnceLock<Tables> = OnceLock::new();
    T.get_or_init(|| {
        let wi = window::wi();
        let wi2: Vec<f32> = wi.iter().map(|v| v * v).collect();
        let sum_wi4 = wi2.iter().map(|&v| (v as f64) * (v as f64)).sum();
        let wr = window::wr();
        let sum_wr = wr.iter().map(|&v| v as f64).sum();
        let wr_dft = (0..=WR_DFT_HALF)
            .map(|k| {
                let mut acc = wr[WR_HALF] as f64;
                for n in 1..=WR_HALF {
                    acc += 2.0
                        * wr[WR_HALF + n] as f64
                        * (TAU * (k * n % 16384) as f64 / 16384.0).cos();
                }
                acc as f32
            })
            .collect();
        let cos256 = (0..256).map(|k| (TAU * k as f64 / 256.0).cos()).collect();
        let sin256 = (0..256).map(|k| (TAU * k as f64 / 256.0).sin()).collect();
        Tables {
            wi2,
            sum_wi4,
            wr,
            sum_wr,
            wr_dft,
            cos256,
            sin256,
        }
    })
}

fn wr_at(k: i64) -> f64 {
    let a = k.unsigned_abs() as usize;
    if a > WR_DFT_HALF {
        0.0
    } else {
        tables().wr_dft[a] as f64
    }
}

/// 1 フレームの分析の結果（量子化の前）。
#[derive(Clone, Debug)]
pub struct Analysis {
    /// 精密化した基本周波数 ω̂0 [rad/サンプル]（§5.1.5）
    pub w0: f32,
    /// 高調波の本数 L̂（式 31）
    pub l: usize,
    /// 帯の数 K̂（式 34）
    pub k: usize,
    /// 帯ごとの有声/無声 v̂k、添字 1..=k
    pub band_voiced: [bool; MAX_K + 1],
    /// 高調波ごとの有声/無声（属する帯の判定）、添字 1..=l
    pub voiced: [bool; MAX_L + 1],
    /// スペクトル振幅 M̂l（式 43・44）、添字 1..=l
    pub m: [f32; MAX_L + 1],
    /// 帯ごとの有声の尺度 Dk（式 35・36）、添字 1..=k
    pub d: [f32; MAX_K + 1],
    /// 初期ピッチ P̂I [サンプル]（§5.1.2）
    pub pitch_initial: f32,
    /// E(P̂I)（式 37 の条件に使う）
    pub e_initial: f32,
    /// フレームのエネルギー ξ0（式 40）
    pub xi0: f32,
}

impl Analysis {
    /// 分析の値そのままの `MbeParams`（ω̂0・L̂。`gamma` は 0、`log2_m` は log2 M̂l）。
    pub fn to_params(&self) -> MbeParams {
        self.on_grid(self.w0, self.l)
    }

    /// 量子化した基本周波数 `w0` と本数 `l` の格子へ写した `MbeParams`（本実装の選択。規格は ω̂0 の量子化で L が変わる場合を書かない）。
    ///
    /// 格子の高調波 l（周波数 l·w0）を分析の格子の位置 f = l·w0/ω̂0 に置き、振幅は M̂ の線形補間（端は端の値）、
    /// 有声/無声は f に最も近い分析の高調波の判定を取る。`w0` = ω̂0・`l` = L̂ なら分析の値そのもの。
    pub fn on_grid(&self, w0: f32, l: usize) -> MbeParams {
        let raw = MbeParams {
            kind: ParamKind::Voice,
            w0: self.w0,
            l: self.l,
            voiced: self.voiced,
            log2_m: [0.0; MAX_L + 1],
            m: self.m,
            gamma: 0.0,
        };
        resample(&raw, w0, l)
    }
}

/// `p`（ω0 = `p.w0`、本数 `p.l`）を基本周波数 `w0`・本数 `l` の格子へ写す（本実装の選択。[`Analysis::on_grid`] の本体）。
///
/// 新しい格子の高調波 l（周波数 l·w0）を元の格子の位置 f = l·w0/p.w0 に置き、振幅 `m` は線形補間（端は端の値）、
/// 有声/無声は f に最も近い元の高調波の判定を取る。`log2_m` は log2 `m`（2^−3 で下を切る）。`kind` は Voice、`gamma` は 0。
pub fn resample(p: &MbeParams, w0: f32, l: usize) -> MbeParams {
    let l = l.clamp(1, MAX_L);
    let pl = p.l.clamp(1, MAX_L);
    let ratio = w0 as f64 / p.w0 as f64;
    let mut voiced = [false; MAX_L + 1];
    let mut m = [0.0f32; MAX_L + 1];
    let mut log2_m = [0.0f32; MAX_L + 1];
    for idx in 1..=l {
        let f = idx as f64 * ratio;
        let amp = if f <= 1.0 {
            p.m[1]
        } else if f >= pl as f64 {
            p.m[pl]
        } else {
            let i = f.floor() as usize;
            let d = (f - i as f64) as f32;
            (1.0 - d) * p.m[i] + d * p.m[i + 1]
        };
        let near = (f.round() as usize).clamp(1, pl);
        voiced[idx] = p.voiced[near];
        m[idx] = amp;
        log2_m[idx] = log2_floor(amp);
    }
    MbeParams {
        kind: ParamKind::Voice,
        w0,
        l,
        voiced,
        log2_m,
        m,
        gamma: 0.0,
    }
}

/// 量子化に渡す log2 M̂l の下限（本実装の選択）。無音で M̂l = 0 のとき −∞ にしないため。
/// 2^−3（16 bit の振幅で約 0.25）は全速度の利得の量子化の最小（付属書 E の −2.84）の近く。
pub const LOG2_FLOOR: f32 = -3.0;

/// log2 `m`（[`LOG2_FLOOR`] で下を切る）。
pub fn log2_floor(m: f32) -> f32 {
    if m > 0.0 {
        m.log2().max(LOG2_FLOOR)
    } else {
        LOG2_FLOOR
    }
}

/// 複素数（f64 の組）。
#[derive(Clone, Copy, Debug, Default)]
struct C {
    re: f64,
    im: f64,
}

impl C {
    fn norm2(self) -> f64 {
        self.re * self.re + self.im * self.im
    }
}

/// ω0 での高調波の当てはめ（式 25〜28）。
struct Fit {
    /// 高調波 l の帯の bin の範囲 ⌈al⌉..⌈bl⌉（排他）、添字 1..=本数
    lo: Vec<usize>,
    hi: Vec<usize>,
    /// Sw(m, ω0)、m = 0..=128
    synth: [C; 129],
    /// Σ_m |WR(⌊64m − 16384 l ω0/2π + .5⌋)|²（式 28・43 の分母）、添字 l
    wsum: Vec<f64>,
}

/// 式 25〜28: 高調波の帯ごとに Al(ω0) を最小二乗で当てはめた合成スペクトル。bin は 0..=128 に限る。
fn fit(sw: &[C; 256], w0: f64) -> Fit {
    let mut synth = [C::default(); 129];
    let mut lo = vec![0];
    let mut hi = vec![0];
    let mut wsum = vec![0.0];
    let scale = 256.0 / TAU * w0;
    let mut l = 1usize;
    loop {
        let a = (scale * (l as f64 - 0.5)).ceil().max(0.0) as usize;
        if a > 128 {
            break;
        }
        let b = ((scale * (l as f64 + 0.5)).ceil() as usize).min(129);
        let off = 16384.0 / TAU * l as f64 * w0;
        let mut num = C::default();
        let mut den = 0.0;
        for (m, s) in sw.iter().enumerate().take(b).skip(a) {
            let w = wr_at((64.0 * m as f64 - off + 0.5).floor() as i64);
            num.re += s.re * w;
            num.im += s.im * w;
            den += w * w;
        }
        if den > 0.0 {
            let al = C {
                re: num.re / den,
                im: num.im / den,
            };
            for (m, out) in synth.iter_mut().enumerate().take(b).skip(a) {
                let w = wr_at((64.0 * m as f64 - off + 0.5).floor() as i64);
                *out = C {
                    re: al.re * w,
                    im: al.im * w,
                };
            }
        }
        lo.push(a);
        hi.push(b);
        wsum.push(den);
        l += 1;
    }
    Fit {
        lo,
        hi,
        synth,
        wsum,
    }
}

/// MBE 音声分析器（BABA §5）。入力の保持、前後のフレームの E(P)、ピッチ追跡と有声/無声の状態を持つ。
#[derive(Clone, Debug)]
pub struct Analyzer {
    hp: HighPass,
    /// 高域通過後の s(n)。`buf[BUF − 1]` が最後に入れたサンプル
    buf: Vec<f32>,
    /// E(P) の列: [0] = 分析するフレーム、[1] = 1 フレーム先
    e_queue: [Vec<f64>; 2],
    /// E−1(P̂−1)、E−2(P̂−2)
    e_m1: f64,
    e_m2: f64,
    /// P̂−1（P̂−2 は式 12 で E−2(P̂−2) の値としてしか使わないので、値を `e_m2` に持つ）
    p_m1: f64,
    /// ξmax
    xi_max: f64,
    /// 前フレームの帯の判定 v̂k(−1)
    prev_band: [bool; MAX_K + 1],
}

impl Default for Analyzer {
    fn default() -> Self {
        Self::new()
    }
}

impl Analyzer {
    /// 付属書 A の初期値で作る。入力の保持は 0 で埋める（最初の 3 フレームの分析は入力の前の無音を含む）。
    pub fn new() -> Self {
        let buf = vec![0.0; BUF];
        let e0 = error_function(&buf, NEWEST);
        Self {
            hp: HighPass::new(),
            buf,
            e_queue: [e0.clone(), e0],
            e_m1: 0.0,
            e_m2: 0.0,
            p_m1: 100.0,
            xi_max: 100000.0,
            prev_band: [false; MAX_K + 1],
        }
    }

    /// 160 サンプルを入れて、[`LOOKAHEAD`] サンプル前を中心とするフレームを分析する。
    pub fn push(&mut self, pcm: &[i16; FRAME]) -> Analysis {
        self.buf.copy_within(FRAME.., 0);
        for (i, &x) in pcm.iter().enumerate() {
            self.buf[BUF - FRAME + i] = self.hp.step(x as f32);
        }
        let e2 = error_function(&self.buf, NEWEST);
        let [e0, e1] = std::mem::take(&mut self.e_queue);
        let (ip, e_pi) = self.initial_pitch(&e0, &e1, &e2);
        self.e_queue = [e1, e2];
        self.analyze(ip, e_pi)
    }

    /// §5.1.2〜5.1.4: 初期ピッチ P̂I の添字と E(P̂I)。追跡の状態を進める。
    fn initial_pitch(&mut self, e0: &[f64], e1: &[f64], e2: &[f64]) -> (usize, f64) {
        // 式 10〜12: 後ろ向き
        let (lo, hi) = range_around(self.p_m1);
        let ib = argmin(e0, lo, hi);
        let ceb = e0[ib] + self.e_m1 + self.e_m2;

        // 式 13〜17: 前向き
        let mut m2 = [0.0f64; PITCH_COUNT];
        for (i1, v) in m2.iter_mut().enumerate() {
            let (a, b) = range_around(pitch_of(i1));
            *v = e2[argmin(e2, a, b)];
        }
        let mut cef = [0.0f64; PITCH_COUNT];
        for (i0, c) in cef.iter_mut().enumerate() {
            let (a, b) = range_around(pitch_of(i0));
            let best = (a..=b)
                .map(|i1| e1[i1] + m2[i1])
                .fold(f64::INFINITY, f64::min);
            *c = e0[i0] + best;
        }
        let i0 = argmin(&cef, 0, PITCH_COUNT - 1);
        let p0 = pitch_of(i0);
        // 約数の検査（式 18〜20）: 小さい約数から
        let mut nmax = 1;
        while p0 / (nmax + 1) as f64 >= 21.0 {
            nmax += 1;
        }
        let mut ifw = i0;
        for n in (2..=nmax).rev() {
            let isub = nearest_pitch(p0 / n as f64);
            let c = cef[isub];
            let c0 = cef[i0];
            if (c <= 0.85 && c <= 1.7 * c0) || (c <= 0.4 && c <= 3.5 * c0) || c <= 0.05 {
                ifw = isub;
                break;
            }
        }
        // 式 21〜23
        let ii = if ceb <= 0.48 || ceb <= cef[ifw] {
            ib
        } else {
            ifw
        };
        self.e_m2 = self.e_m1;
        self.e_m1 = e0[ii];
        self.p_m1 = pitch_of(ii);
        (ii, e0[ii])
    }

    /// §5.1.5〜5.3: ピッチの精密化・有声/無声・スペクトル振幅。
    #[allow(clippy::needless_range_loop)] // 式の添字 m のまま書く
    fn analyze(&mut self, ip: usize, e_pi: f64) -> Analysis {
        let t = tables();
        // 式 29: Sw(m) = Σ s(n) wR(n) e^{−j2πmn/256}、n = −110..=110
        let mut sw = [C::default(); 256];
        for (m, out) in sw.iter_mut().enumerate() {
            let mut acc = C::default();
            for i in 0..=2 * WR_HALF {
                let n = i as i64 - WR_HALF as i64;
                let x = self.buf[(CENTER as i64 + n) as usize] as f64 * t.wr[i] as f64;
                let k = ((m as i64 * n).rem_euclid(256)) as usize;
                acc.re += x * t.cos256[k];
                acc.im -= x * t.sin256[k];
            }
            *out = acc;
        }

        // 式 24: 10 候補の ER を比べる
        let pi_ = pitch_of(ip);
        let mut best = (f64::INFINITY, TAU / pi_);
        for d in [-9.0, -7.0, -5.0, -3.0, -1.0, 1.0, 3.0, 5.0, 7.0, 9.0] {
            let w0 = TAU / (pi_ + d / 8.0);
            let f = fit(&sw, w0);
            let upper = (((0.9254 * PI / w0 - 0.5).floor()) * 256.0 / TAU * w0).floor();
            let upper = (upper.max(0.0) as usize).min(128);
            let er: f64 = (50..=upper)
                .map(|m| {
                    let s = f.synth[m];
                    C {
                        re: sw[m].re - s.re,
                        im: sw[m].im - s.im,
                    }
                    .norm2()
                })
                .sum();
            if er < best.0 {
                best = (er, w0);
            }
        }
        let w0 = best.1;
        let l = harmonics_of(w0);
        let k = bands_of(l);
        let f = fit(&sw, w0);
        let lo = |h: usize| f.lo.get(h).copied().unwrap_or(129).min(129);
        let hi = |h: usize| f.hi.get(h).copied().unwrap_or(129).min(129);

        // 式 35・36
        let mut d = [0.0f32; MAX_K + 1];
        for (kk, dk) in d.iter_mut().enumerate().take(k + 1).skip(1) {
            let a = lo(3 * kk - 2);
            let b = if kk < k { hi(3 * kk) } else { hi(l) };
            let (mut num, mut den) = (0.0, 0.0);
            for m in a..b {
                let s = f.synth[m];
                num += C {
                    re: sw[m].re - s.re,
                    im: sw[m].im - s.im,
                }
                .norm2();
                den += sw[m].norm2();
            }
            *dk = if den > 0.0 { (num / den) as f32 } else { 1.0 };
        }

        // 式 38〜42
        let w00 = t.wr_dft[0] as f64;
        let xi_lf: f64 = sw[..64].iter().map(|s| s.norm2()).sum::<f64>() / (w00 * w00);
        let xi_hf: f64 = sw[64..=128].iter().map(|s| s.norm2()).sum::<f64>() / (w00 * w00);
        let xi0 = xi_lf + xi_hf;
        self.xi_max = if xi0 > self.xi_max {
            0.5 * self.xi_max + 0.5 * xi0
        } else if 0.99 * self.xi_max + 0.01 * xi0 > 20000.0 {
            0.99 * self.xi_max + 0.01 * xi0
        } else {
            20000.0
        };
        let mut mxi = (0.0025 * self.xi_max + xi0) / (0.01 * self.xi_max + xi0);
        if xi_lf < 5.0 * xi_hf {
            mxi *= (xi_lf / (5.0 * xi_hf)).sqrt();
        }

        // 式 37
        let mut band_voiced = [false; MAX_K + 1];
        for kk in 1..=k {
            let base = 1.0 - 0.3096 * (kk - 1) as f64 * w0;
            let theta = if e_pi > 0.5 && kk >= 2 {
                0.0
            } else if self.prev_band[kk] {
                0.5625 * base * mxi
            } else {
                0.45 * base * mxi
            };
            band_voiced[kk] = (d[kk] as f64) < theta;
        }
        self.prev_band = band_voiced;

        // 式 43・44
        let mut voiced = [false; MAX_L + 1];
        let mut m = [0.0f32; MAX_L + 1];
        for h in 1..=l {
            let v = band_voiced[band_of(h, k)];
            voiced[h] = v;
            let (a, b) = (lo(h), hi(h));
            let e: f64 = (a..b).map(|mm| sw[mm].norm2()).sum();
            m[h] = if b <= a {
                0.0
            } else if v {
                let den = f.wsum.get(h).copied().unwrap_or(0.0);
                if den > 0.0 {
                    (e / den).sqrt() as f32
                } else {
                    0.0
                }
            } else {
                ((e / (b - a) as f64).sqrt() / t.sum_wr) as f32
            };
        }

        Analysis {
            w0: w0 as f32,
            l,
            k,
            band_voiced,
            voiced,
            m,
            d,
            pitch_initial: pi_ as f32,
            e_initial: e_pi as f32,
            xi0: xi0 as f32,
        }
    }
}

/// 0.8 P ≤ P_i ≤ 1.2 P（式 10・14・16）を満たす候補の添字の範囲（両端を含む）。空なら最も近い 1 点。
fn range_around(p: f64) -> (usize, usize) {
    let lo = ((0.8 * p - 21.0) / 0.5 - 1e-9).ceil().max(0.0) as usize;
    let hi = (((1.2 * p - 21.0) / 0.5 + 1e-9).floor()).min((PITCH_COUNT - 1) as f64);
    if hi < 0.0 || lo as f64 > hi {
        let n = nearest_pitch(p);
        return (n, n);
    }
    (lo, hi as usize)
}

/// 集合 {21, 21.5, …, 122} で p に最も近い要素の添字。
fn nearest_pitch(p: f64) -> usize {
    (((p - 21.0) / 0.5).round().max(0.0) as usize).min(PITCH_COUNT - 1)
}

/// v[lo..=hi] の最小の添字（同値は小さい添字）。
fn argmin(v: &[f64], lo: usize, hi: usize) -> usize {
    let mut best = lo;
    for i in lo..=hi {
        if v[i] < v[best] {
            best = i;
        }
    }
    best
}

/// 式 5〜9: `buf` の添字 `center` を中心とするフレームの E(P)、P = 21, 21.5, …, 122。
fn error_function(buf: &[f32], center: usize) -> Vec<f64> {
    let t = tables();
    let n = 2 * WI_HALF + 1;
    // 式 9: sLPF(j)、j = −150..=150
    let mut slpf = vec![0.0f64; n];
    for (i, out) in slpf.iter_mut().enumerate() {
        let c = center as i64 + i as i64 - WI_HALF as i64;
        let mut acc = buf[c as usize] as f64 * HLPF[0] as f64;
        for j in 1..=LPF_HALF {
            acc += HLPF[j] as f64
                * (buf[(c - j as i64) as usize] + buf[(c + j as i64) as usize]) as f64;
        }
        *out = acc;
    }
    // a(j) = sLPF(j) wI²(j)
    let a: Vec<f64> = slpf
        .iter()
        .zip(&t.wi2)
        .map(|(&s, &w)| s * w as f64)
        .collect();
    let e0: f64 = slpf
        .iter()
        .zip(&t.wi2)
        .map(|(&s, &w)| s * s * w as f64)
        .sum();
    // 式 7: r(t)、t = 0..=151
    let mut r = [0.0f64; 152];
    for (lag, rv) in r.iter_mut().enumerate() {
        *rv = (0..n.saturating_sub(lag)).map(|j| a[j] * a[j + lag]).sum();
    }
    let rint = |x: f64| -> f64 {
        // 式 8
        let f = x.floor();
        let i = f as usize;
        (1.0 + f - x) * r[i] + (x - f) * r[(i + 1).min(151)]
    };
    (0..PITCH_COUNT)
        .map(|i| {
            let p = pitch_of(i);
            let den = e0 * (1.0 - p * t.sum_wi4);
            if e0 <= 1e-9 || den <= 0.0 {
                return 1.0;
            }
            let nmax = (WI_HALF as f64 / p).floor() as usize;
            let mut s = r[0];
            for k in 1..=nmax {
                s += 2.0 * rint(k as f64 * p);
            }
            (e0 - p * s) / den
        })
        .collect()
}
