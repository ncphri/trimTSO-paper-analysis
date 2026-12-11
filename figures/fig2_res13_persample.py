#!/usr/bin/env python3
# 図2 案 = Set B ＋ 未使用ライブラリでの res13%（サンプルごとの対応のある比較: trimTSO vs x10）
#   20 サンプル（Set B 10 × 2 群）＋ 未使用 3 ライブラリ（T_S44・T_S42・U_S23: trimTSO 0.1503 << x10 1.346 < x11 2.871）
#   2026-12-11 scrub: 旧内部 development arm 名・値は削除（値は internal archive の score 記録に残存）。
# 入力 = run_eb1129.py の採点出力（score_*.tsv・アーム別に res13_pct を含む）を
#   SCORE_DIR 以下から集める。出力 = 対応付きドットプロット（サンプルを軸につなぐ）。
import os, sys, glob
SCORE_DIR = os.environ.get("SCORE_DIR", "")
if not SCORE_DIR or not os.path.isdir(SCORE_DIR):
    sys.exit("set SCORE_DIR to a directory of run_eb1129.py score_*.tsv outputs (draft script)")
try:
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
except ImportError:
    sys.exit("matplotlib required")
# score_*.tsv の行 = アーム × 指標。res13_pct のみ拾う（列名は run_eb1129.py 実装準拠）。
import csv
TSO_ARM = "trimTSO"   # display label（旧内部 work label = "P_" 接頭辞の値はここで正規化）
def norm_arm(a):
    return TSO_ARM if a.startswith("P_") else a
data = {}  # (sample, arm) -> res13_pct
for f in sorted(glob.glob(os.path.join(SCORE_DIR, "score_*.tsv"))):
    sample = os.path.basename(f)[len("score_"):-len(".tsv")]
    for r in csv.reader(open(f), delimiter="\t"):
        if len(r) >= 3 and r[-1].startswith("res13"):
            try: data[(sample, norm_arm(r[0]))] = float(r[1])
            except ValueError: pass
arms = ["x10", TSO_ARM]
pts = [(s, a) for (s, a) in data if a in arms]
samples = sorted({s for s, a in pts})
fig, ax = plt.subplots(figsize=(8, 5))
for i, s in enumerate(samples):
    xs = [0 if a == "x10" else 1 for a in arms]
    ys = [data.get((s, a)) for a in arms]
    if all(y is not None for y in ys):
        ax.plot(xs, ys, "-o", alpha=0.5, label=s if i == 0 else None)
ax.set_xticks([0, 1]); ax.set_xticklabels(arms); ax.set_yscale("log")
ax.set_ylabel("res13 %"); ax.set_title("res13 per sample: x10 vs trimTSO")
out = os.environ.get("OUT", os.path.join(os.path.dirname(os.path.abspath(__file__)), "fig2.pdf"))
fig.savefig(out); print("wrote", out)
