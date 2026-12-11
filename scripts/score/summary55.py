#!/usr/bin/env python3
# summary55.py — ext55 §2: battery 集計（未使用3ライブラリー・arm 毎の加重 res13%/zero%/lost%）
# battery/real_<S>.tsv（run_eb1129 verbatim 出力）を読むだけ。出力 = work/ext51/battery_summary55.tsv
import glob, os, collections
W = "work/ext55"
rows = []
agg = collections.defaultdict(lambda: collections.Counter())  # arm -> n, res, zero
lost = collections.defaultdict(lambda: [0, 0])                # arm -> pairs, lost
per = collections.defaultdict(dict)                           # (sample,arm)->res13%
for f in sorted(glob.glob(f"{W}/battery/real_*.tsv")):
    S = os.path.basename(f)[len("real_"):-len(".tsv")]
    for ln in open(f):
        p = ln.rstrip("\n").split("\t")
        if len(p) > 3 and p[0] == "LOST" and p[2] != "MISSING":
            prs = int(p[3].split("=")[1]); ls = int(p[4].split("=")[1].split("%")[0])
            lost[p[2]][0] += prs; lost[p[2]][1] += ls
        elif len(p) > 5 and p[1] != "MISSING" and p[2] in ("R1", "R2"):
            n = int(p[3]); z = int(p[4]); r13 = float(p[5])
            agg[p[1]]["n"] += n; agg[p[1]]["res"] += r13 * n / 100.0; agg[p[1]]["zero"] += z
            per[(S, p[1])]["n"] = per[(S, p[1])].get("n", 0) + n
            per[(S, p[1])]["res"] = per[(S, p[1])].get("res", 0) + r13 * n / 100.0
            per[(S, p[1])]["zero"] = per[(S, p[1])].get("zero", 0) + z
with open(f"{W}/battery_summary55.tsv", "w") as w:
    w.write("scope\tsample\tarm\tn_reads\tres13%\tzero%\tlost%\n")
    for (S, arm), d in sorted(per.items()):
        m = max(d["n"], 1)
        w.write(f"sample\t{S}\t{arm}\t{d['n']}\t{100*d['res']/m:.4f}\t{100*d['zero']/m:.4f}\t\n")
    for arm in ("none", "trimTSO", "x10", "x11"):
        if arm not in agg: continue
        c = agg[arm]; m = max(c["n"], 1)
        lp, ll = lost[arm]
        w.write(f"TOTAL\tALL3\t{arm}\t{c['n']}\t{100*c['res']/m:.4f}\t{100*c['zero']/m:.4f}\t{100*ll/max(lp,1):.4f}\n")
print(open(f"{W}/battery_summary55.tsv").read())
