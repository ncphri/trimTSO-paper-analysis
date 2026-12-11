#!/usr/bin/env python3
# 表1 案 = 実データの型別割合と trimTSO/x10 残存数
#   res13 リード 4,550,561（52.79%）の型別 ＋ x10 切り残し 16,378 本内訳（A 72.21%・B 27.68%）＋ trimTSO 除去率 100.00%
# 入力 = posclass62u.py / posclass64 のカバレッジ出力（TSV: sample, type, count...）。
#   実行時: POSCLASS_TSV=/path/to/posclass62_coverage.tsv
# 出力 = stdout TSV（型 × [res13 本数, 割合%, x10 残存, P 残存]）。
# 注 = 集計セルの正確な列名は posclass62u.py 実装に依存。ここでは骨案（列名は実行環境で調整）。
import os, sys, csv
p = os.environ.get("POSCLASS_TSV", "")
if not p or not os.path.exists(p):
    sys.exit("set POSCLASS_TSV to posclass62/64 coverage TSV (this is a draft script)")
rows = list(csv.DictReader(open(p), delimiter="\t"))
agg = {}
for r in rows:
    t = r.get("type") or r.get("posclass")
    agg[t] = agg.get(t, 0) + sum(int(v) for k, v in r.items() if k != t and v.isdigit())
for t, n in sorted(agg.items(), key=lambda kv: -kv[1]):
    print(f"{t}\t{n}")
