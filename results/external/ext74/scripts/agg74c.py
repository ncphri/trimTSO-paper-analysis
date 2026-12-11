#!/usr/bin/env python3
# agg74c.py — ext70 の end70c 出力（末端 4 ジオメトリ・全長拡張）から
# 「末端断片の k 分布（k=13 vs k>=14）」を全 run 分テーブル化 → score/endfrag_from70c.tsv
import glob, os, re
R = "work/ext70/scan"
out = "work/ext74/score/endfrag_from70c.tsv"
rows = []
for f in sorted(glob.glob(os.path.join(R, "end70c_EXT_*.tsv"))):
    txt = open(f).read()
    n = int(re.search(r"n=(\d+)", txt.split("\n")[0]).group(1))
    label = re.search(r"label=(\S+)", txt.split("\n")[0]).group(1)
    fname = re.search(r"file=(\S+)", txt.split("\n")[0]).group(1)
    cur = None
    for line in txt.split("\n"):
        m = re.match(r"^(paperRLBtso|paperRLBtsorc)\t", line)
        if m:
            cur = m.group(1); continue
        if cur and line.strip().startswith(("pre5_hist", "suf5_hist", "pre3_hist", "suf3_hist")):
            key, hist = line.strip().split("=")
            vals = [int(x) for x in hist.split(":")]
            k13 = vals[0]; k14p = sum(vals[1:])
            rows.append([label, os.path.basename(fname), cur, key, k13, k14p, n])
with open(out, "w") as w:
    w.write("sample\tfile\tcand\tgeom\tk13\tk14plus\tn_reads\n")
    for r in rows:
        w.write("\t".join(map(str, r)) + "\n")
print("wrote", out)
# サンプル別に末端ジオメトリ合計（k13 / k14+）を集約
from collections import defaultdict
agg = defaultdict(lambda: [0, 0])
for s, f, c, g, a, b, n in rows:
    agg[s][0] += a; agg[s][1] += b
print("sample\tend_k13_total\tend_k14plus_total")
for s, (a, b) in sorted(agg.items()):
    print("%s\t%d\t%d" % (s, a, b))
