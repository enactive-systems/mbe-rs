#[test]
fn halfrate_tables_have_spec_sizes_and_known_values() {
    use mbe::tables::halfrate::*;
    assert_eq!(W0_TABLE.len(), 120);
    assert!((W0_TABLE[0] - 0.049971).abs() < 1e-6);
    assert_eq!(&L_TABLE[..7], &[9, 9, 9, 9, 9, 9, 10]);
    assert!((DG[0] + 2.0).abs() < 1e-6 && (DG[1] + 0.67).abs() < 1e-6);
    assert!((PRBA24[0][0] - 0.526055).abs() < 1e-6);
    assert!((HOC_B8[0][0] - 0.323968).abs() < 1e-6);
    assert_eq!(VUV[0], [1; 8]);
}

/// W0_TABLE は ω0/2π [周期/サンプル]。2π 倍すると BABA-1 §4.1 の推定範囲（2π/123.125〜2π/19.875）に入り、
/// 付属書 A の L 欄は L = floor(0.4627 / W0_TABLE[b0]) と全 120 行で一致する（0.4627 = 0.9254/2 は付属書 A への当てはめで得た定数）。
#[test]
fn w0_table_is_cycles_per_sample_and_consistent_with_l() {
    use mbe::tables::halfrate::*;
    let tau = 2.0 * std::f64::consts::PI;
    let (lo, hi) = (tau / 123.125, tau / 19.875);
    for b0 in 0..120 {
        let w = tau * W0_TABLE[b0] as f64;
        assert!(w >= lo - 1e-4 && w <= hi + 1e-4, "b0={b0} w0={w}");
        let l = (0.4627 / W0_TABLE[b0] as f64).floor() as u8;
        assert_eq!(l, L_TABLE[b0], "b0={b0}");
        assert!(l as usize <= mbe::MAX_L);
    }
}

#[test]
fn silence_params_follow_baba1_eq_1_to_3() {
    let s = mbe::MbeParams::silence();
    assert_eq!(s.l, 14);
    assert!((s.w0 - 2.0 * std::f32::consts::PI / 32.0).abs() < 1e-7);
    assert!(s.voiced.iter().all(|&v| !v));
}

/// 取り込んだ表が規格の付属書 A〜G と一致する（`scripts/mbe/setup-refs.sh` で作る抽出テキストが要る）。
#[test]
#[ignore]
fn halfrate_tables_match_the_spec_annexes() {
    use mbe::tables::halfrate::*;
    let dir = std::env::var("MBE_SPEC_DIR").expect("MBE_SPEC_DIR を設定する");
    // 相対パスはリポジトリの直下から読む（cargo test の cwd は crate ディレクトリ）
    let base = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).to_path_buf();
    let text = std::fs::read_to_string(base.join(&dir).join("baba1_raw.txt")).unwrap();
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
    // 付属書 A: "b0 L ω0" の3列、行は "n L w"
    let mut seen = [false; 120];
    for l in section("Annex A (Normative)", "Annex B (Normative)") {
        let t: Vec<&str> = l.split_whitespace().collect();
        if t.len() == 3 {
            if let (Ok(n), Ok(len), Ok(w)) = (
                t[0].parse::<usize>(),
                t[1].parse::<u8>(),
                t[2].parse::<f32>(),
            ) {
                if n < 120 && t[2].contains('.') {
                    assert_eq!(L_TABLE[n], len, "L b0={n}");
                    assert!((W0_TABLE[n] - w).abs() < 1e-5, "w0 b0={n}");
                    seen[n] = true;
                }
            }
        }
    }
    assert!(seen.iter().all(|&s| s), "付属書 A の全 120 行を読めた");
    // 付属書 D: "n Δγ"
    let mut dg_seen = 0;
    for l in section("Annex D (Normative)", "Annex E (Normative)") {
        let t: Vec<&str> = l.split_whitespace().collect();
        if t.len() == 2 && t[1].contains('.') {
            if let (Ok(n), Ok(v)) = (t[0].parse::<usize>(), t[1].parse::<f32>()) {
                assert!((DG[n] - v).abs() < 1e-5, "DG[{n}]");
                dg_seen += 1;
            }
        }
    }
    assert_eq!(dg_seen, 32);
    // 付属書 E（おまけ）: "n g2 g3 g4"
    let mut e_seen = 0;
    for l in section("Annex E (Normative)", "Annex F (Normative)") {
        let t: Vec<&str> = l.split_whitespace().collect();
        if t.len() == 4 && t[1].contains('.') {
            if let (Ok(n), Ok(a), Ok(b), Ok(c)) = (
                t[0].parse::<usize>(),
                t[1].parse::<f32>(),
                t[2].parse::<f32>(),
                t[3].parse::<f32>(),
            ) {
                assert!(
                    (PRBA24[n][0] - a).abs() < 1e-5
                        && (PRBA24[n][1] - b).abs() < 1e-5
                        && (PRBA24[n][2] - c).abs() < 1e-5,
                    "PRBA24[{n}]"
                );
                e_seen += 1;
            }
        }
    }
    assert_eq!(e_seen, 512);
    // 付属書 B: "b1 ν0..ν7"（9 列の整数）
    let mut b_seen = [false; 32];
    for l in section("Annex B (Normative)", "Annex C (Normative)") {
        let t: Vec<&str> = l.split_whitespace().collect();
        if t.len() == 9 {
            let v: Result<Vec<u8>, _> = t.iter().map(|x| x.parse::<u8>()).collect();
            if let Ok(v) = v {
                let n = v[0] as usize;
                assert_eq!(&VUV[n][..], &v[1..], "VUV[{n}]");
                b_seen[n] = true;
            }
        }
    }
    assert!(b_seen.iter().all(|&s| s), "付属書 B の全 32 行を読めた");
    // 付属書 C: "L J1 J2 J3 J4"（L = 9..56）。LMPRBL は L で引くので 0..8 行は 0
    let mut c_seen = [false; mbe::MAX_L + 1];
    for l in section("Annex C (Normative)", "Annex D (Normative)") {
        let t: Vec<&str> = l.split_whitespace().collect();
        if t.len() == 5 {
            let v: Result<Vec<u8>, _> = t.iter().map(|x| x.parse::<u8>()).collect();
            if let Ok(v) = v {
                let n = v[0] as usize;
                assert_eq!(&LMPRBL[n][..], &v[1..], "LMPRBL[{n}]");
                c_seen[n] = true;
            }
        }
    }
    assert!(
        c_seen[9..].iter().all(|&s| s),
        "付属書 C の L = 9〜56 の全 48 行を読めた"
    );
    assert!(LMPRBL[..9].iter().all(|r| *r == [0; 4]));
    // 付属書 F: "b4 G5 G6 G7 G8"
    let parse4 = |l: &str| -> Option<(usize, [f32; 4])> {
        let t: Vec<&str> = l.split_whitespace().collect();
        if t.len() != 5 || !t[1].contains('.') {
            return None;
        }
        let n = t[0].parse::<usize>().ok()?;
        let mut v = [0.0f32; 4];
        for i in 0..4 {
            v[i] = t[i + 1].parse::<f32>().ok()?;
        }
        Some((n, v))
    };
    let close4 = |a: &[f32; 4], b: &[f32; 4]| a.iter().zip(b).all(|(x, y)| (x - y).abs() < 1e-5);
    let mut f_seen = [false; 128];
    for l in section("Annex F (Normative)", "Annex G (Normative)") {
        if let Some((n, v)) = parse4(&l) {
            assert!(close4(&PRBA58[n], &v), "PRBA58[{n}]");
            f_seen[n] = true;
        }
    }
    assert!(f_seen.iter().all(|&s| s), "付属書 F の全 128 行を読めた");
    // 付属書 G: 4 つの表を見出し "Quantization table for bN" で切り替えて読む
    let tables: [&[[f32; 4]]; 4] = [&HOC_B5, &HOC_B6, &HOC_B7, &HOC_B8];
    let mut g_seen = [
        vec![false; 32],
        vec![false; 16],
        vec![false; 16],
        vec![false; 8],
    ];
    let mut cur: Option<usize> = None;
    for l in section("Annex G (Normative)", "Annex H (Normative)") {
        if let Some(rest) = l.trim().strip_prefix("Quantization table for b") {
            cur = rest.trim().parse::<usize>().ok().map(|n| n - 5);
            continue;
        }
        if let (Some(k), Some((n, v))) = (cur, parse4(&l)) {
            assert!(close4(&tables[k][n], &v), "HOC_B{}[{n}]", k + 5);
            g_seen[k][n] = true;
        }
    }
    for (k, s) in g_seen.iter().enumerate() {
        assert!(
            s.iter().all(|&x| x),
            "付属書 G の b{} の全行を読めた",
            k + 5
        );
    }
}
