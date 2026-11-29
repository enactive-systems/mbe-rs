#!/usr/bin/env python3
"""AMBE+ 4000 (RATET 26) の表を Rust へ書き出す。

使い方: gen_tables_ambeplus.py <mbelib_dir> <ambe_plus_vendor_dir> <out.rs>

- mbelib (ISC) の ambe3600x2400_const.h から AmbePlusPRBA24 / AmbePlusPRBA58 / AmbePlusLmprbl。
- ambe2-c (MIT) の AMBE+ の層から AP_GAIN64 (ambeplus_tables.c)・AP4_HOC (ambeplus4000_tables.c)・
  AP4_L2_GAIN / AP4_L2_VQ / AP4_L2_GAIN_B / AP4_L2_SCALE (ambeplus_layer2.c)・AP4_INTERP / AP4_L2X_VQ (ambeplus.c)。
  読むのは名前で指定したこの 4 ファイルだけ (b25_*.c などは開かない)。
"""
import re
import subprocess
import sys
from pathlib import Path

# (ファイル, C の名前, Rust の名前, 型, 次元)
MBELIB = [
    ("ambe3600x2400_const.h", "AmbePlusPRBA24", "PRBA24", "f32", (512, 3)),
    ("ambe3600x2400_const.h", "AmbePlusPRBA58", "PRBA58", "f32", (128, 4)),
    ("ambe3600x2400_const.h", "AmbePlusLmprbl", "LMPRBL", "u8", (57, 4)),
]
AMBE2C = [
    ("ambeplus_tables.c", "AP_GAIN64", "AP_GAIN64", "i16", (64,)),
    ("ambeplus4000_tables.c", "AP4_HOC", "AP4_HOC", "i16", (4, 32, 4)),
    ("ambeplus_layer2.c", "AP4_L2_GAIN", "AP4_L2_GAIN", "i16", (8,)),
    ("ambeplus_layer2.c", "AP4_L2_VQ", "AP4_L2_VQ", "i16", (128, 10)),
    ("ambeplus_layer2.c", "AP4_L2_GAIN_B", "AP4_L2_GAIN_B", "i16", (8,)),
    ("ambeplus_layer2.c", "AP4_L2_SCALE", "AP4_L2_SCALE", "i16", (2,)),
    ("ambeplus.c", "AP4_INTERP", "AP4_INTERP", "i16", (4, 2)),
    ("ambeplus.c", "AP4_L2X_VQ", "AP4_L2X_VQ", "i16", (50, 16)),
]


def strip_comments(s):
    s = re.sub(r"/\*.*?\*/", "", s, flags=re.S)
    return re.sub(r"//[^\n]*", "", s)


def parse(src, cname, dims):
    m = re.search(r"const\s+(?:float|int|int16_t)\s+%s\s*((?:\[\d*\])+)\s*=\s*\{" % cname, src)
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
        for k in range(0, dims[0], 12):
            out.append("    " + ", ".join(fmt(v, ty) for v in nums[k : k + 12]) + ",")
    elif len(dims) == 2:
        w = dims[1]
        for r in range(dims[0]):
            out.append("    [" + ", ".join(fmt(v, ty) for v in nums[r * w : (r + 1) * w]) + "],")
    else:
        a, b, c = dims
        for i in range(a):
            out.append("    [")
            for r in range(b):
                k = (i * b + r) * c
                out.append("        [" + ", ".join(fmt(v, ty) for v in nums[k : k + c]) + "],")
            out.append("    ],")
    out.append("];")
    return "\n".join(out)


def git_rev(path):
    try:
        return subprocess.check_output(["git", "-C", str(path), "rev-parse", "HEAD"], text=True).strip()
    except Exception:
        return "不明"


def main():
    mbelib = Path(sys.argv[1])
    vendor = Path(sys.argv[2])
    outp = Path(sys.argv[3])
    mb_rev = git_rev(mbelib)
    mb_copyright = (mbelib / "COPYRIGHT").read_text().rstrip("\n")
    mit = (vendor / "LICENSE").read_text().rstrip("\n")
    notice = (vendor / "NOTICE.txt").read_text().rstrip("\n")
    head = [
        "// 生成物。手で編集しない。",
        "//",
        "// 生成コマンド: python3 crates/mbe/tools/gen_tables_ambeplus.py captures/mbe_ref/mbelib "
        "crates/ambe-plus/vendor crates/mbe/src/tables/ambeplus.rs",
        "//",
        "// 出典 1: mbelib (https://github.com/szechyjs/mbelib) ambe3600x2400_const.h, rev " + mb_rev,
        "//   PRBA24 = AmbePlusPRBA24、PRBA58 = AmbePlusPRBA58、LMPRBL = AmbePlusLmprbl。",
        "// 出典 2: ambe2-c の AMBE+ の層 (crates/ambe-plus/vendor/src の ambeplus_tables.c・ambeplus4000_tables.c・",
        "//   ambeplus_layer2.c・ambeplus.c、MIT)。値は C の int16_t のまま (Q の扱いは ambeplus::params の doc と PROVENANCE.md)。",
        "//   AP_GAIN64 はチップ (AMBE-3000R) で測った値。",
        "//   ⚠AP4_HOC・AP4_L2_*・AP4_L2X_VQ・AP4_INTERP はチップの表ではなく、逆コンパイル由来の合成器 (blip25 の合成の中核) に",
        "//   当てはめた暫定値 (設計 §4。当て直しはしない)。",
        "//",
        "// 以下は mbelib の COPYRIGHT の全文(ISC)。",
        "//",
    ]
    head += ["// " + l if l else "//" for l in mb_copyright.split("\n")]
    head += ["//", "// 以下は crates/ambe-plus/vendor/NOTICE.txt と LICENSE の全文(MIT)。", "//"]
    head += ["// " + l if l else "//" for l in notice.split("\n")]
    head += ["//"]
    head += ["// " + l if l else "//" for l in mit.split("\n")]
    parts = ["\n".join(head), "", "#![allow(clippy::excessive_precision)]", ""]
    for fname, cname, rname, ty, dims in MBELIB:
        src = strip_comments((mbelib / fname).read_text())
        parts.append("#[rustfmt::skip]")
        parts.append(emit(rname, ty, dims, parse(src, cname, dims)))
        parts.append("")
    for fname, cname, rname, ty, dims in AMBE2C:
        src = strip_comments((vendor / "src" / fname).read_text())
        parts.append("#[rustfmt::skip]")
        parts.append(emit(rname, ty, dims, parse(src, cname, dims)))
        parts.append("")
    # 検算: mbelib の AmbePlusPRBA24/58 と ambe2-c の AP_PRBA24/58 (Q11) が一致すること (丸めの差 0.5 以内)
    apsrc = strip_comments((vendor / "src" / "ambeplus_tables.c").read_text())
    mbsrc = strip_comments((mbelib / "ambe3600x2400_const.h").read_text())
    for mb, apn, dims in [("AmbePlusPRBA24", "AP_PRBA24", (512, 3)), ("AmbePlusPRBA58", "AP_PRBA58", (128, 4))]:
        x = [float(v) for v in parse(mbsrc, mb, dims)]
        y = [float(v) for v in parse(apsrc, apn, (dims[0] * dims[1],))]
        worst = max(abs(a * 2048 - b) for a, b in zip(x, y))
        assert worst <= 0.5, (mb, worst)
        print("%s × 2048 と %s の差の最大 %.4f" % (mb, apn, worst), file=sys.stderr)
    outp.write_text("\n".join(parts))


main()
