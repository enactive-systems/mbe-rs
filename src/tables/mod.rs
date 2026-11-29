//! 規格の量子化表。
//!
//! `halfrate` は mbelib（ISC）の表から `tools/gen_tables.py` で生成した。
//! 単位: `W0_TABLE` は BABA-1 付属書 A の ω0 欄の値そのままで、**ω0/2π [周期/サンプル]** である
//! （§4.1 は推定範囲を 2π/123.125 ≤ ω0 ≤ 2π/19.875 [rad/サンプル] と定めるが、付属書 A の値は
//! 0.008125〜0.049971 = 1/123.08〜1/20.01）。`MbeParams.w0` [rad/サンプル] へは **2π を掛けて**換算する。

//!
//! `ambeplus` は mbelib（ISC）の `AmbePlus*` と ambe2-c の AMBE+ の層（MIT）の表から `tools/gen_tables_ambeplus.py` で生成した。
//! int16 の表は C の値のまま（Q11 などの単位は `ambeplus::params` の doc）。

pub mod ambeplus;
pub mod dstar;
pub mod halfrate;
pub mod imbe;
