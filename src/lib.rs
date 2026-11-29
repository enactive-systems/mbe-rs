//! MBE 系ボコーダの復号ライブラリ（クリーンルーム実装）。
//!
//! 設計は `docs/superpowers/specs/2026-11-21-mbe-codec-crate-design.md`、出自は `PROVENANCE.md`。
//! 層: `fec` → `halfrate`(frame/params/decoder) → `enhance` → `synth`、トーンは `tone`。
//! AMBE+ 4000（RATET 26、T79）は `ambeplus`(fec/frame/params/decoder)。

pub mod ambeplus;
pub mod analysis;
pub mod dstar;
pub mod enhance;
pub mod fec;
pub mod halfrate;
pub mod imbe;
pub mod synth;
pub mod tables;
pub mod tone;
pub mod types;

pub use types::{FRAME_SAMPLES, MAX_L, MbeParams, ParamKind};
