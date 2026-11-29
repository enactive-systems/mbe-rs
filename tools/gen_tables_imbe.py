#!/usr/bin/env python3
"""mbelib の imbe7200x4400_const.h から全速度(IMBE 7200x4400、TIA-102.BABA)の表を Rust へ書き出す。

使い方: gen_tables_imbe.py <mbelib_dir> <out.rs>

取り込む表(すべて数値の事実。mbelib の ISC の表示を付ける):
  quantstep → HOC_STEP   (BABA §6.3.2 表 3: 高次 DCT 係数の一様量子化の刻み、ビット数 1..10)
  standdev  → HOC_SD     (BABA §6.3.2 表 4: 高次 DCT 係数の標準偏差、C_i,2..C_i,10)
  B2        → GAIN_LEVELS(BABA 付属書 E: G̃1 の 6 ビット非一様量子化)
  ba        → GAIN_BITS / GAIN_STEP(BABA 付属書 F: G̃2..G̃6 のビット数と刻み、L = 9..56)
  hoba      → HOC_BITS   (BABA 付属書 G: b8..b_{L+1} のビット数、L = 9..56)
  ImbeJi    → BLOCK_LEN  (BABA 付属書 J: 6 ブロックの長さ、L = 9..56)

mbelib の bo(優先度の並べ替えの表)は取り込まない。代わりに BABA §7.1 の手順(図 22 の走査)を
付属書 F・G のビット数から組み立て、mbelib の bo と全 L で一致することをここで確かめる(一致しなければ止まる)。
付属書 J も式 65・66 の規則から作り直して一致を確かめる。
"""
import re
import subprocess
import sys
from pathlib import Path


def strip_comments(s):
    s = re.sub(r"/\*.*?\*/", "", s, flags=re.S)
    return re.sub(r"//[^\n]*", "", s)


def parse(src, cname, total):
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
    assert len(nums) == total, (cname, len(nums), total)
    return nums


def f32(v):
    return v if ("." in v or "e" in v.lower()) else v + ".0"


def emit_1d(name, ty, vals, per_line=8):
    out = ["pub const %s: [%s; %d] = [" % (name, ty, len(vals))]
    for k in range(0, len(vals), per_line):
        out.append("    " + ", ".join(vals[k : k + per_line]) + ",")
    out.append("];")
    return "\n".join(out)


def emit_2d(name, ty, rows):
    w = len(rows[0])
    out = ["pub const %s: [[%s; %d]; %d] = [" % (name, ty, w, len(rows))]
    for r in rows:
        out.append("    [" + ", ".join(r) + "],")
    out.append("];")
    return "\n".join(out)


def k_of(L):
    # 式 48
    return (L + 2) // 3 if L <= 36 else 12


def widths(L, gain_bits, hoc_bits):
    """b0..b_{L+2} のビット数(式 45・49、付属書 E・F・G、§6.5)。"""
    w = [8, k_of(L), 6] + list(gain_bits) + list(hoc_bits[: L - 6]) + [1]
    assert len(w) == L + 3
    return w


def priority_order(L, w):
    """§7.1 の並べ替え: û0 の MSB から û7 の LSB までの 88 ビットが、どの (b の番号, ビット) か。"""
    scan = []
    for row in range(10, -1, -1):  # 図 22: 上の行(ビット 10)から下へ、各行は左(b3)から右(b_{L+1})へ
        for m in range(3, L + 2):
            if w[m] > row:
                scan.append((m, row))
    k = w[1]
    assert len(scan) == 73 - k, (L, len(scan), k)
    order = [(0, b) for b in range(7, 1, -1)]  # û0 の上位 6 ビット = b0 の上位 6 ビット
    order += [(2, 5), (2, 4), (2, 3)]  # û0 のビット 5..3 = b2 のビット 5..3
    order += scan[:39]  # û0 のビット 2..0 と û1..û3
    order += [(1, b) for b in range(k - 1, -1, -1)]  # û4 の頭から b1 の全ビット
    order += [(2, 2), (2, 1)]
    order += scan[39:]  # û7 のビット 4 まで
    order += [(2, 0), (0, 1), (0, 0), (L + 2, 0)]  # û7 のビット 3..0
    assert len(order) == 88
    return order


def block_lengths(L):
    """式 65・66: Σ J = L、⌊L/6⌋ ≤ J_i ≤ J_{i+1} ≤ ⌈L/6⌉。"""
    lo = L // 6
    extra = L - 6 * lo
    return [lo] * (6 - extra) + [lo + 1] * extra


def main():
    mbelib = Path(sys.argv[1])
    outp = Path(sys.argv[2])
    src = strip_comments((mbelib / "imbe7200x4400_const.h").read_text())
    rev = subprocess.check_output(["git", "-C", str(mbelib), "rev-parse", "HEAD"], text=True).strip()
    copyright_ = (mbelib / "COPYRIGHT").read_text().rstrip("\n")

    # mbelib の quantstep は [11] と宣言して 10 個だけ初期化している(11 個目は 0)
    m = re.search(r"quantstep\s*\[11\]\s*=\s*\{([^}]*)\}", src)
    quantstep = re.findall(r"-?\d*\.\d+|-?\d+", m.group(1))
    assert len(quantstep) == 10, quantstep
    standdev = parse(src, "standdev", 9)
    b2 = parse(src, "B2", 64)
    ba = parse(src, "ba", 48 * 5 * 2)
    hoba = parse(src, "hoba", 48 * 50)
    ji = parse(src, "ImbeJi", 48 * 6)
    bo = parse(src, "bo", 48 * 79 * 2)

    gain_bits = [[str(int(float(ba[(r * 5 + c) * 2]))) for c in range(5)] for r in range(48)]
    gain_step = [[f32(ba[(r * 5 + c) * 2 + 1]) for c in range(5)] for r in range(48)]
    # mbelib の誤りを規格の値へ直す(規格が正。PROVENANCE 第 2 期 課題 C)。
    # 付属書 F の L = 23、Ĝ5(b̂6)の刻みは規格(PDF の版面)で 0.058000、mbelib は 0.068000。
    # 規格では 4 ビットの Ĝ5 の刻みはどの L でも 0.058000(L = 19..25)。付属書 F・G の他の 1511 個は全部一致。
    assert gain_step[23 - 9][3] == "0.068000", gain_step[23 - 9][3]
    gain_step[23 - 9][3] = "0.058000"
    hoc_bits = [[str(int(v)) for v in hoba[r * 50 : (r + 1) * 50]] for r in range(48)]
    blk = [[str(int(v)) for v in ji[r * 6 : (r + 1) * 6]] for r in range(48)]

    # 検算: 付属書 J は式 65・66 の規則そのもの、付属書 G の非零の数は L − 6 − (J が 1 のブロック数) に収まる、
    # 総ビット数は 88、§7.1 の並べ替えは mbelib の bo と一致
    for r in range(48):
        L = r + 9
        assert [int(x) for x in blk[r]] == block_lengths(L), L
        gb = [int(x) for x in gain_bits[r]]
        hb = [int(x) for x in hoc_bits[r]]
        assert all(v == 0 for v in hb[L - 6 :]), L
        w = widths(L, gb, hb)
        assert sum(w) == 88, (L, sum(w))
        order = priority_order(L, w)
        ours = order[6:85]
        theirs = [(int(bo[(r * 79 + i) * 2]), int(bo[(r * 79 + i) * 2 + 1])) for i in range(79)]
        assert ours == theirs, (L, [(i, a, b) for i, (a, b) in enumerate(zip(ours, theirs)) if a != b][:5])

    head = ["// 生成物。手で編集しない。", "//",
            "// 生成コマンド: python3 crates/mbe/tools/gen_tables_imbe.py captures/mbe_ref/mbelib crates/mbe/src/tables/imbe.rs",
            "// 出典: mbelib (https://github.com/szechyjs/mbelib) imbe7200x4400_const.h, rev " + rev,
            "// 規格との突き合わせ: tests/imbe_tables.rs(付属書 E・F・G・J と表 3・4。MBE_SPEC_DIR を渡す ignore の試験)。",
            "// 生成スクリプトは付属書 J を式 65・66 から、§7.1 の並べ替えを付属書 F・G から作り直し、mbelib の bo と全 L で一致を確かめている。",
            "// mbelib の誤りを 1 か所だけ規格の値へ直している: GAIN_STEP の L = 23・Ĝ5(mbelib 0.068000 → 付属書 F 0.058000)。",
            "//", "// 以下は mbelib の COPYRIGHT の全文(ISC)。", "//"]
    head += ["// " + l if l else "//" for l in copyright_.split("\n")]
    parts = ["\n".join(head), "", "#![allow(clippy::excessive_precision)]", ""]

    def add(doc, body):
        parts.append(doc)
        parts.append("#[rustfmt::skip]")
        parts.append(body)
        parts.append("")

    add("/// BABA §6.3.2 表 3: 高次 DCT 係数の一様量子化の刻み。添字はビット数 − 1（1..=10 ビット）。",
        emit_1d("HOC_STEP", "f32", [f32(v) for v in quantstep], 10))
    add("/// BABA §6.3.2 表 4: 高次 DCT 係数 C̃i,k の標準偏差。添字は k − 2（k = 2..=10）。",
        emit_1d("HOC_SD", "f32", [f32(v) for v in standdev], 9))
    add("/// BABA 付属書 E: G̃1 の量子化値。添字は b̃2（0..=63）。",
        emit_1d("GAIN_LEVELS", "f32", [f32(v) for v in b2], 4))
    add("/// BABA 付属書 F: G̃2..G̃6（b̃3..b̃7）のビット数 B̃m。行は L̃ − 9（L̃ = 9..=56）。",
        emit_2d("GAIN_BITS", "u8", gain_bits))
    add("/// BABA 付属書 F: G̃2..G̃6 の刻み Δ̃m。行は L̃ − 9。L̃ = 23 の G̃5 は mbelib の誤り（0.068）を付属書 F の値（0.058）へ直してある。",
        emit_2d("GAIN_STEP", "f32", gain_step))
    add("/// BABA 付属書 G: b̃8..b̃_{L̃+1} のビット数（[C̃1,2 .. C̃1,J̃1, .., C̃6,2 .. C̃6,J̃6] の順）。行は L̃ − 9、列 L̃ − 6 以降は 0。",
        emit_2d("HOC_BITS", "u8", hoc_bits))
    add("/// BABA 付属書 J: 6 ブロックの長さ J̃1..J̃6。行は L̃ − 9。",
        emit_2d("BLOCK_LEN", "u8", blk))
    outp.write_text("\n".join(parts))


main()
