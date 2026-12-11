#!/usr/bin/env python3
# 表2 案 = 主要検定 3 つと効果量（eval_design_20261205.md §9 narrowed primary・凍結）
#   ① res13%: trimTSO vs x10（優位性・両側精密 Wilcoxon 2^n 完全列挙・Holm m=3・HL+95%CI）
#   ② classified%: TOST δ=±0.1pp（同等性）＋ 95%CI 併記
#   ③ lost%: 安全性（% 単位・中央値差）
#   ＋感度分析（log 比対応付き t・post-hoc 明記）
# 入力 = narrowed_primary53.tsv（§9 凍結 3 検定・内部アーカイブ産出・NARROWED_TSV で指定）。ここでは整形のみ。
import os, sys, csv
p = os.environ.get("NARROWED_TSV", "")
if not p or not os.path.exists(p):
    sys.exit("set NARROWED_TSV to narrowed_primary53.tsv (internal archive output・draft script)")
rows = list(csv.reader(open(p), delimiter="\t"))
w = max(len(r) for r in rows)
for r in rows:
    print(" | ".join(c.ljust(14) for c in r))
