#!/usr/bin/env python3
# merge71.py — ext70 採点表（参照）＋ ext71 新採点（x10_RLB/x11_RLB＋sub1m x11）を
# 8 arm 並列の res13% 比較表（RLB 窓・我々窓）に統合する。引数: <score70_dir> <score71_dir> <out_tsv>
import sys, os, re

d70, d71, OUT = sys.argv[1], sys.argv[2], sys.argv[3]

def parse(path):
    """-> {(arm, mate): res13%}；LOST 行・MISSING は無視（LOST は別途保持）"""
    out = {}
    if not os.path.exists(path):
        return out
    for line in open(path):
        f = line.rstrip("\n").split("\t")
        if len(f) < 6 or f[0].startswith("#") or f[0].startswith("LOST"):
            continue
        sample, arm, mate = f[0], f[1], f[2]
        try:
            out[(arm, mate)] = float(f[5])
        except ValueError:
            pass
    return out

SAMPLES = [("EXT_HCM31", "full"), ("EXT_HCM107", "sub1m"), ("EXT_HCM11", "sub1m"),
           ("EXT_RVA100s", "full"), ("EXT_RVA13s", "full"),
           ("CTRL_100sI", "sub1m"), ("CTRL_13sI", "sub1m")]
ARMS = ["none", "trimTSO", "trimTSO_RLB", "trimTSO_NEB", "x10", "x11", "x10_RLB", "x11_RLB"]

def get(d70, d71, S, basis, win, arm):
    """win: 'RLB'/'our'。70 の既存表 → 71 の新表の順で探す。-> (value_R1, value_R2, src)"""
    # 70 側: eb1129_{win}_{S}[_sub1m].tsv
    fn70 = f"eb1129_{win}_{S}{'_sub1m' if basis=='sub1m' else ''}.tsv"
    t70 = parse(os.path.join(d70, fn70))
    # 71 側: eb71129_{win}_{S}[_sub1m]_new.tsv
    fn71 = f"eb71129_{win}_{S}{'_sub1m' if basis=='sub1m' else ''}_new.tsv"
    t71 = parse(os.path.join(d71, fn71))
    for t, src in ((t71, "71"), (t70, "70")):
        if (arm, "R1") in t:
            return t.get((arm, "R1")), t.get((arm, "R2")), src
    return None, None, "-"

hdr = ["sample", "basis", "arm", "RLBwin_R1", "RLBwin_R2", "ourwin_R1", "ourwin_R2", "src"]
rows = [hdr]
for S, basis in SAMPLES:
    for arm in ARMS:
        r1, r2, srcR = get(d70, d71, S, basis, "RLB", arm)
        o1, o2, srcO = get(d70, d71, S, basis, "our", arm)
        if srcR == "-" and srcO == "-":
            rows.append([S, basis, arm, "未実行", "未実行", "未実行", "未実行", "-"])
            continue
        fmt = lambda v: "" if v is None else f"{v:.2f}"
        rows.append([S, basis, arm, fmt(r1), fmt(r2), fmt(o1), fmt(o2),
                     (srcR if srcR != "-" else srcO)])
with open(OUT, "w") as f:
    f.write("\t".join(hdr) + "\n")
    for r in rows[1:]:
        f.write("\t".join(map(str, r)) + "\n")
# 画面出力
w = [max(len(str(r[i])) for r in rows) for i in range(len(hdr))]
for r in rows:
    print("  ".join(str(x).ljust(w[i]) for i, x in enumerate(r)))
