#!/usr/bin/env python3
"""mbelib の ambe3600x2450_const.h から半速度(AMBE+2 3600x2450)の表を Rust へ書き出す。

使い方: gen_tables.py <mbelib_dir> <out.rs>
"""
import re
import subprocess
import sys
from pathlib import Path

# (C の名前, Rust の名前, 型, 次元)
TABLES = [
    ("AmbeW0table", "W0_TABLE", "f32", (120,)),
    ("AmbeLtable", "L_TABLE", "u8", (120,)),
    ("AmbeVuv", "VUV", "u8", (32, 8)),
    ("AmbeLmprbl", "LMPRBL", "u8", (57, 4)),
    ("AmbeDg", "DG", "f32", (32,)),
    ("AmbePRBA24", "PRBA24", "f32", (512, 3)),
    ("AmbePRBA58", "PRBA58", "f32", (128, 4)),
    ("AmbeHOCb5", "HOC_B5", "f32", (32, 4)),
    ("AmbeHOCb6", "HOC_B6", "f32", (16, 4)),
    ("AmbeHOCb7", "HOC_B7", "f32", (16, 4)),
    ("AmbeHOCb8", "HOC_B8", "f32", (8, 4)),
]


def strip_comments(s):
    s = re.sub(r"/\*.*?\*/", "", s, flags=re.S)
    return re.sub(r"//[^\n]*", "", s)


def parse(src, cname, dims):
    m = re.search(r"const\s+(?:float|int)\s+%s\s*((?:\[\d+\])+)\s*=\s*\{" % cname, src)
    assert m, cname
    i = m.end() - 1
    depth = 0
    for j in range(i, len(src)):
        if src[j] == "{":
            depth += 1
        elif src[j] == "}":
            depth -= 1
            if depth == 0:
                break
    body = src[i : j + 1]
    nums = re.findall(r"-?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?", body)
    total = 1
    for d in dims:
        total *= d
    assert len(nums) == total, (cname, len(nums), total)
    return nums


def fmt(v, ty):
    if ty == "f32":
        return v if ("." in v or "e" in v.lower()) else v + ".0"
    return str(int(v))


def emit(name, ty, dims, nums):
    t = ty
    for d in reversed(dims):
        t = "[%s; %d]" % (t, d)
    out = ["pub const %s: %s = [" % (name, t)]
    if len(dims) == 1:
        for k in range(0, dims[0], 8):
            out.append("    " + ", ".join(fmt(v, ty) for v in nums[k : k + 8]) + ",")
    else:
        w = dims[1]
        for r in range(dims[0]):
            out.append("    [" + ", ".join(fmt(v, ty) for v in nums[r * w : (r + 1) * w]) + "],")
    out.append("];")
    return "\n".join(out)


def main():
    mbelib = Path(sys.argv[1])
    outp = Path(sys.argv[2])
    src = strip_comments((mbelib / "ambe3600x2450_const.h").read_text())
    rev = subprocess.check_output(["git", "-C", str(mbelib), "rev-parse", "HEAD"], text=True).strip()
    copyright_ = (mbelib / "COPYRIGHT").read_text().rstrip("\n")
    head = ["// 生成物。手で編集しない。", "//",
            "// 生成コマンド: python3 crates/mbe/tools/gen_tables.py captures/mbe_ref/mbelib crates/mbe/src/tables/halfrate.rs",
            "// 出典: mbelib (https://github.com/szechyjs/mbelib) ambe3600x2450_const.h, rev " + rev,
            "//", "// 以下は mbelib の COPYRIGHT の全文(ISC)。", "//"]
    head += ["// " + l if l else "//" for l in copyright_.split("\n")]
    parts = ["\n".join(head), "", "#![allow(clippy::excessive_precision)]", ""]
    for cname, rname, ty, dims in TABLES:
        parts.append("#[rustfmt::skip]")
        parts.append(emit(rname, ty, dims, parse(src, cname, dims)))
        parts.append("")
    outp.write_text("\n".join(parts))


main()
