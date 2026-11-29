//! 全速度の表（mbelib の ISC の表から生成）の検算。
#![allow(clippy::collapsible_if)] // 抜き出しテキストの行の読み方を段ごとに書く

use mbe::tables::imbe::*;

#[test]
fn imbe_tables_have_spec_sizes_and_known_values() {
    assert!((GAIN_LEVELS[0] + 2.842205).abs() < 1e-6);
    assert!((GAIN_LEVELS[63] - 8.695827).abs() < 1e-6);
    assert!(
        GAIN_LEVELS.windows(2).all(|w| w[0] < w[1]),
        "付属書 E は単調増加"
    );
    // §10 の例（L = 16、表 6・7）
    assert_eq!(GAIN_BITS[16 - 9], [6, 6, 6, 5, 5]);
    let s = GAIN_STEP[16 - 9];
    for (a, b) in s
        .iter()
        .zip([0.04650f32, 0.03015, 0.02520, 0.04060, 0.03696])
    {
        assert!((a - b).abs() < 1e-6);
    }
    assert_eq!(&HOC_BITS[16 - 9][..10], &[6, 6, 5, 4, 4, 3, 3, 3, 3, 2]);
    // 表 7 の刻み = 表 3 × 表 4（例: Ĉ3,3 は 4 ビット → .40 × .241 = .0964）
    let want = [
        0.04605f32, 0.04605, 0.08596, 0.09640, 0.12280, 0.15665, 0.19955, 0.15665, 0.19955, 0.20485,
    ];
    let ks = [2usize, 2, 2, 3, 2, 3, 2, 3, 2, 3];
    for (i, (&b, (&w, &k))) in HOC_BITS[16 - 9][..10]
        .iter()
        .zip(want.iter().zip(ks.iter()))
        .enumerate()
    {
        let step = HOC_STEP[b as usize - 1] * HOC_SD[k - 2];
        assert!((step - w).abs() < 1e-5, "b{} {step} {w}", i + 8);
    }
    assert_eq!(BLOCK_LEN[16 - 9], [2, 2, 3, 3, 3, 3]);
    // 付属書 F の L = 23・Ĝ5 は mbelib（0.068）ではなく規格の 0.058（生成スクリプトで直した値）
    assert!((GAIN_STEP[23 - 9][3] - 0.058).abs() < 1e-7);
}

/// 取り込んだ表が規格の付属書 E・F・G・J、表 3・4、付属書 H（`fec::ANNEX_H` の転記）と一致する
/// （`scripts/mbe/setup-refs.sh` で作る抽出テキストが要る）。
#[test]
#[ignore]
fn imbe_tables_match_the_spec_annexes() {
    let dir = std::env::var("MBE_SPEC_DIR").expect("MBE_SPEC_DIR を設定する");
    let base = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).to_path_buf();
    let text = std::fs::read_to_string(base.join(&dir).join("baba_raw.txt")).unwrap();
    let section = |start: &str, end: &str| -> Vec<String> {
        // 目次にも同じ見出しがあるので、本文側（最後の出現）から読む
        let a = text.rfind(start).expect(start);
        let rest = &text[a..];
        let b = rest[start.len()..]
            .find(end)
            .map(|x| x + start.len())
            .unwrap_or(rest.len());
        rest[..b]
            .lines()
            .map(|l| l.replace('\u{2212}', "-"))
            .collect()
    };
    let num = |s: &str| s.trim_start_matches('^').trim().parse::<f32>().ok();

    // 付属書 E: "n 値"
    let mut seen = [false; 64];
    for l in section("Annex E Gain Quantizer Levels", "Annex F") {
        let t: Vec<&str> = l.split_whitespace().collect();
        if t.len() == 2 {
            if let (Ok(n), Some(v)) = (t[0].parse::<usize>(), num(t[1])) {
                if n < 64 && t[1].contains('.') {
                    assert!((GAIN_LEVELS[n] - v).abs() < 1e-6, "E n={n}");
                    seen[n] = true;
                }
            }
        }
    }
    assert!(seen.iter().all(|&s| s), "付属書 E の 64 行");

    // 付属書 F: "L ^ Gm ^ bm B Δ"
    let mut nf = 0;
    for l in section("Annex F BitAllocation", "Annex G") {
        let t: Vec<&str> = l.split_whitespace().collect();
        if t.len() == 7 && t[1] == "^" && t[2].starts_with('G') {
            let lv: usize = t[0].parse().unwrap();
            let m: usize = t[2][1..].parse().unwrap();
            let bits: u8 = t[5].parse().unwrap();
            let step: f32 = t[6].parse().unwrap();
            assert_eq!(GAIN_BITS[lv - 9][m - 2], bits, "F L={lv} G{m}");
            assert!(
                (GAIN_STEP[lv - 9][m - 2] - step).abs() < 1e-7,
                "F L={lv} G{m}"
            );
            nf += 1;
        }
    }
    assert_eq!(nf, 48 * 5, "付属書 F の行数");

    // 付属書 G: "L ^ Ci;k ^ bm B"。b の番号は 8 から順に並ぶ
    let mut ng = 0;
    for l in section("Annex G BitAllocation", "Annex H") {
        let t: Vec<&str> = l.split_whitespace().collect();
        if t.len() == 6 && t[1] == "^" && t[2].starts_with('C') && t[4].starts_with('b') {
            let lv: usize = t[0].parse().unwrap();
            let m: usize = t[4][1..].parse().unwrap();
            let bits: u8 = t[5].parse().unwrap();
            assert_eq!(HOC_BITS[lv - 9][m - 8], bits, "G L={lv} b{m}");
            ng += 1;
        }
    }
    assert_eq!(ng, (3..=50).sum::<usize>(), "付属書 G の行数");

    // 付属書 J: "L J1..J6"
    let mut nj = 0;
    for l in section("Annex J LogMagnitude", "Annex K") {
        let t: Vec<u8> = l
            .split_whitespace()
            .filter_map(|x| x.parse().ok())
            .collect();
        if t.len() == 7 && (9..=56).contains(&t[0]) {
            assert_eq!(&BLOCK_LEN[t[0] as usize - 9][..], &t[1..], "J L={}", t[0]);
            nj += 1;
        }
    }
    assert_eq!(nj, 48);

    // 付属書 H: "s cA(n) cB(n)"
    let mut nh = 0;
    let parse_c = |s: &str| -> Option<(u8, u8)> {
        let s = s.strip_prefix('c')?;
        let (j, rest) = s.split_once('(')?;
        Some((j.parse().ok()?, rest.trim_end_matches(')').parse().ok()?))
    };
    for l in section("Annex H Bit Frame Format", "Annex I") {
        let t: Vec<&str> = l.split_whitespace().collect();
        if t.len() == 3 {
            if let (Ok(s), Some(a), Some(b)) = (t[0].parse::<usize>(), parse_c(t[1]), parse_c(t[2]))
            {
                assert_eq!(mbe::imbe::fec::ANNEX_H[s], [a, b], "H s={s}");
                nh += 1;
            }
        }
    }
    assert_eq!(nh, 72);

    // 表 3・4（§6.3.2 の本文）: "ビット数 刻み" と "Ci;k σ"
    let body = section(
        "6.3.2 Encoding the Higher Order",
        "6.4 Spectral Amplitudes Decoding",
    );
    let mut n3 = 0;
    let mut n4 = 0;
    for l in &body {
        let t: Vec<&str> = l.split_whitespace().collect();
        if t.len() == 2 {
            // 表 3 の小数点は抜き出しで「:」になり、末尾に ESC（0x1b）が付く（"1 1:2\x1b"）
            if let (Ok(b), Some(v)) = (
                t[0].parse::<usize>(),
                num(&t[1].replace(':', ".").replace('\u{1b}', "")),
            ) {
                if (1..=10).contains(&b) {
                    assert!((HOC_STEP[b - 1] - v).abs() < 1e-6, "表 3 B={b}");
                    n3 += 1;
                }
            }
            if let (Some(k), Some(v)) = (
                t[0].strip_prefix("Ci;")
                    .and_then(|k| k.parse::<usize>().ok()),
                num(t[1]),
            ) {
                assert!((HOC_SD[k - 2] - v).abs() < 1e-6, "表 4 k={k}");
                n4 += 1;
            }
        }
    }
    assert_eq!((n3, n4), (10, 9), "表 3・4 の行数");
}
