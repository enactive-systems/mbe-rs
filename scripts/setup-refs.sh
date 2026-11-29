#!/usr/bin/env bash
# 参照素材(規格のテキスト・mbelib)を captures/mbe_ref/ へ用意する。冪等。
# 規格 PDF と抜き出したテキストはコミットしない(.gitignore で /captures/mbe_ref/ を除外)。
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
REF="$ROOT/captures/mbe_ref"
MBELIB_REV=9a04ed5c78176a9965f3d43f7aa1b1f5330e771f
PDFTOTEXT="${PDFTOTEXT:-$(command -v pdftotext || echo /opt/homebrew/bin/pdftotext)}"
mkdir -p "$REF/spec"
[ -s "$REF/spec/baba.txt" ] || "$PDFTOTEXT" -layout "$HOME/Downloads/TIA-102.BABA_2003.pdf" "$REF/spec/baba.txt"
[ -s "$REF/spec/baba1.txt" ] || "$PDFTOTEXT" -layout "$HOME/Downloads/TIA-102.BABA-1 Final for Publication.pdf" "$REF/spec/baba1.txt"
# 表の検算用: 付属書の表は -raw の方が行がきれいに取れる
[ -s "$REF/spec/baba_raw.txt" ] || "$PDFTOTEXT" -raw "$HOME/Downloads/TIA-102.BABA_2003.pdf" "$REF/spec/baba_raw.txt"
[ -s "$REF/spec/baba1_raw.txt" ] || "$PDFTOTEXT" -raw "$HOME/Downloads/TIA-102.BABA-1 Final for Publication.pdf" "$REF/spec/baba1_raw.txt"
if [ ! -d "$REF/mbelib/.git" ]; then
  git clone https://github.com/szechyjs/mbelib "$REF/mbelib"
fi
git -C "$REF/mbelib" checkout -q "$MBELIB_REV"
ls -l "$REF/spec/baba.txt" "$REF/spec/baba1.txt" "$REF/mbelib/ambe3600x2450_const.h"
