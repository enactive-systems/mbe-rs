//! greyfoxsolid/vocoder の D-STAR の参照データ（`test/refframes`、GPL のリポジトリ同梱のデータ。コミットしない）を読む。
//! 場所は環境変数 `MBE_DSTAR_REF`（`.../vocoder/test/refframes`）。読むのはデータの形式だけで、コードは見ていない:
//! - `*.ambe`: 9 バイトのフレームの列（D-STAR の空中の順）。先頭が `AMBE` なら 4 バイトの見出しを飛ばす（ircDDBGateway の形式）。
//! - `dstar_en_US_chip_level_db.txt`: `dstar_en_US_ircddbgateway.ambe` を実チップが復号したフレームごとの音量 [dB re full scale]。
//!   `#` の行は注記。
//! - `dstar_chip_harmonics.txt`: 実チップが b0 ごとに鳴らした高調波の本数（列: b0 L）。
#![allow(dead_code)]

use std::path::PathBuf;

pub fn ref_dir() -> Option<PathBuf> {
    std::env::var_os("MBE_DSTAR_REF").map(PathBuf::from)
}

pub fn read_ambe(path: &std::path::Path) -> Vec<[u8; 9]> {
    let d = std::fs::read(path).expect("ambe ファイル");
    let off = if d.starts_with(b"AMBE") { 4 } else { 0 };
    d[off..].as_chunks::<9>().0.to_vec()
}

pub fn read_numbers(path: &std::path::Path) -> Vec<Vec<f64>> {
    std::fs::read_to_string(path)
        .expect("数値の表")
        .lines()
        .filter(|l| !l.trim_start().starts_with('#') && !l.trim().is_empty())
        .map(|l| {
            l.split_whitespace()
                .map(|v| v.parse().expect("数値"))
                .collect()
        })
        .collect()
}

/// 160 サンプルの RMS を dB re full scale（RMS / 32768）で。無音は −100dB で下から切る。
pub fn level_dbfs(x: &[i16; 160]) -> f64 {
    let e: f64 = x.iter().map(|&v| (v as f64) * (v as f64)).sum::<f64>() / 160.0;
    let db = 10.0 * (e / (32768.0 * 32768.0)).max(1e-10).log10();
    db.max(-100.0)
}
