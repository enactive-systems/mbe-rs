//! AMBE+ 4000（AMBE-3000R の RATET 26 = 4000 bps + 2400 bps の誤り訂正、ARIB STD-T79 の音声）。
//!
//! 公開の規格は無い。出自は PROVENANCE.md 第 2 期 A1: ambe2-c の AMBE+ の層（`ambeplus.c`・`ambeplus_fec.c`・表、MIT）を
//! 読んで実装し、その層が呼ぶ合成器の関数の働きは TIA-102.BABA-1 §4.4（対数振幅）・BABA §8（強調）・§11（合成）で置き換えた。
//! 単位が注記だけでは決まらない量（補正の表の Q、無声の大きさ）は `crates/ambe-plus` を外から動かして測った。
//!
//! 層: `fec`（128 → 80 ビット）→ `frame`（欄・種類）→ `params`（MBE パラメータ、前半・後半フレーム）→ `decoder`（通し）。

pub mod decoder;
pub mod fec;
pub mod frame;
pub mod params;
