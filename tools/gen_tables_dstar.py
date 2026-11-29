#!/usr/bin/env python3
"""AMBE 3600x2400 (D-STAR) の表を Rust へ書き出す。

使い方: gen_tables_dstar.py <mbelib_dir> <ambe_plus_vendor_dir> <out.rs>

- mbelib (ISC) の ambe3600x2400_const.h から AmbePlusLtable / AmbePlusVuv / AmbePlusDg / AmbePlusHOCb5..b8。
  (PRBA24 / PRBA58 / Lmprbl は同じファイルから tables::ambeplus が取り込み済みなので使い回す。)
- ambe2-c (MIT) の ambeplus_tables.c の AP_HOC・AP_VOICING は**検算にだけ**使う (Rust へは書き出さない):
  AmbePlusHOCb5..b8 × 2048 と AP_HOC (Q11) の差が丸めの範囲か、AmbePlusVuv と AP_VOICING の
  2 ビットずつの帯の旗が一致するか。読むのは名前で指定したこのファイルだけ (b25_*.c などは開かない)。
"""
import re
import subprocess
import sys
from pathlib import Path

# (C の名前, Rust の名前, 型, 次元)
MBELIB = [
    ("AmbePlusLtable", "L_TABLE_MBELIB", "u8", (126,)),
    ("AmbePlusVuv", "VUV", "u8", (16, 8)),
    ("AmbePlusDg", "DG", "f32", (64,)),
    ("AmbePlusHOCb5", "HOC_B5", "f32", (16, 4)),
    ("AmbePlusHOCb6", "HOC_B6", "f32", (16, 4)),
    ("AmbePlusHOCb7", "HOC_B7", "f32", (16, 4)),
    ("AmbePlusHOCb8", "HOC_B8", "f32", (16, 4)),
]


def strip_comments(s):
    s = re.sub(r"/\*.*?\*/", "", s, flags=re.S)
    return re.sub(r"//[^\n]*", "", s)


def parse(src, cname, dims):
    m = re.search(r"const\s+(?:float|int|int16_t|uint32_t)\s+%s\s*((?:\[\d*\])+)\s*=\s*\{" % cname, src)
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
    return str(int(float(v)))


def emit(name, ty, dims, nums):
    t = ty
    for d in reversed(dims):
        t = "[%s; %d]" % (t, d)
    out = ["pub const %s: %s = [" % (name, t)]
    if len(dims) == 1:
        for k in range(0, dims[0], 12):
            out.append("    " + ", ".join(fmt(v, ty) for v in nums[k : k + 12]) + ",")
    else:
        w = dims[1]
        for r in range(dims[0]):
            out.append("    [" + ", ".join(fmt(v, ty) for v in nums[r * w : (r + 1) * w]) + "],")
    out.append("];")
    return "\n".join(out)


def git_rev(path):
    try:
        return subprocess.check_output(["git", "-C", str(path), "rev-parse", "HEAD"], text=True).strip()
    except Exception:
        return "不明"


def check_against_ambe2c(mbsrc, apsrc):
    # AmbePlusHOCb5..b8 (16 x 4 の 4 冊) × 2048 と AP_HOC[256] (Q11、4 冊 × 16 × 4 の順)
    hoc = []
    for k in range(5, 9):
        hoc += [float(v) for v in parse(mbsrc, "AmbePlusHOCb%d" % k, (16, 4))]
    ap = [float(v) for v in parse(apsrc, "AP_HOC", (256,))]
    worst = max(abs(a * 2048 - b) for a, b in zip(hoc, ap))
    assert worst <= 0.5, ("AP_HOC", worst)
    print("AmbePlusHOCb5..b8 × 2048 と AP_HOC の差の最大 %.4f" % worst, file=sys.stderr)
    # AmbePlusVuv[16][8] と AP_VOICING[16]: 帯 k (0..7) の旗は AP_VOICING のビット 2(7−k) と 2(15−k)
    vuv = [int(float(v)) for v in parse(mbsrc, "AmbePlusVuv", (16, 8))]
    apv = [int(v) for v in parse(apsrc, "AP_VOICING", (16,))]
    for i in range(16):
        for k in range(8):
            a = (apv[i] >> (2 * (7 - k))) & 1
            b = (apv[i] >> (2 * (15 - k))) & 1
            assert a == b == vuv[8 * i + k], ("AP_VOICING", i, k)
    print("AmbePlusVuv と AP_VOICING の帯の旗が 16 × 8 で一致", file=sys.stderr)


def main():
    mbelib = Path(sys.argv[1])
    vendor = Path(sys.argv[2])
    outp = Path(sys.argv[3])
    mb_rev = git_rev(mbelib)
    mb_copyright = (mbelib / "COPYRIGHT").read_text().rstrip("\n")
    mbsrc = strip_comments((mbelib / "ambe3600x2400_const.h").read_text())
    apsrc = strip_comments((vendor / "src" / "ambeplus_tables.c").read_text())
    check_against_ambe2c(mbsrc, apsrc)
    head = [
        "// 生成物。手で編集しない。",
        "//",
        "// 生成コマンド: python3 crates/mbe/tools/gen_tables_dstar.py captures/mbe_ref/mbelib "
        "crates/ambe-plus/vendor crates/mbe/src/tables/dstar.rs",
        "//",
        "// 出典: mbelib (https://github.com/szechyjs/mbelib) ambe3600x2400_const.h, rev " + mb_rev,
        "//   L_TABLE_MBELIB = AmbePlusLtable (mbelib の高調波の本数。比べるためだけに持つ。既定はチップで測った則)、",
        "//   VUV = AmbePlusVuv、DG = AmbePlusDg、HOC_B5..B8 = AmbePlusHOCb5..b8。",
        "//   PRBA24 / PRBA58 / LMPRBL は同じファイルの AmbePlus* を tables::ambeplus から使う。",
        "// 検算 (生成時): HOC_B5..B8 × 2048 は ambe2-c (MIT) の AP_HOC (Q11) と丸めの範囲で一致、VUV は AP_VOICING と一致。",
        "//",
        "// 以下は mbelib の COPYRIGHT の全文(ISC)。",
        "//",
    ]
    head += ["// " + l if l else "//" for l in mb_copyright.split("\n")]
    parts = ["\n".join(head), "", "#![allow(clippy::excessive_precision)]", ""]
    for cname, rname, ty, dims in MBELIB:
        parts.append("#[rustfmt::skip]")
        parts.append(emit(rname, ty, dims, parse(mbsrc, cname, dims)))
        parts.append("")
    outp.write_text("\n".join(parts))


main()
