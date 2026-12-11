#!/usr/bin/env python3
# agg74b.py — scan/end74b_*.tsv を集約して score/end74b_summary.tsv を生成
import glob, os, re
base = "work/ext74"
rows = []
for f in sorted(glob.glob(os.path.join(base, "scan", "end74b_*.tsv"))):
    d = {}
    for line in open(f):
        if line.startswith("#"):
            continue
        k, v = line.rstrip("\n").split("\t")
        d[k] = v
    name = os.path.basename(f)[len("end74b_"):-4]
    n = int(d["n_reads"]); a = int(d["any13_reads"])
    t = int(d["term_reads"]); i = int(d["int_reads"]); b = int(d["both_reads"])
    t14 = int(d["term_reads_k14plus"]); i14 = int(d["int_reads_k14plus"])
    pct = lambda x: "%.3f" % (100.0 * x / n) if n else "0"
    rows.append([name, n, a, pct(a), t, pct(t), i, pct(i), b, t14, pct(t14), i14,
                 d["khist_term_13to36"], d["khist_int_13to36"]])
hdr = ["file", "n_reads", "any13", "any13%", "term", "term%", "int", "int%", "both",
       "term_k14+", "term_k14+%", "int_k14+", "khist_term_13to36", "khist_int_13to36"]
out = os.path.join(base, "score", "end74b_summary.tsv")
with open(out, "w") as w:
    w.write("\t".join(hdr) + "\n")
    for r in rows:
        w.write("\t".join(map(str, r)) + "\n")
print("wrote", out, "rows:", len(rows))
w = 14
print("".join(x.ljust(w) for x in hdr[:12]))
for r in rows:
    print("".join(str(x)[:w].ljust(w) for x in r[:12]))
