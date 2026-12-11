#!/usr/bin/env python3
# 補足 S7 ＝ 内部 3 指標統一表（our 窓 4 群＋ RLB 窓 4 群＋突合 17/17 注記）
# 転記元（創作禁止・全数値 verbatim 転記）:
#   - group77.tsv（ext77 群集計・wavg 列・GROUP77_TSV 環境変数で指定、既定 = ../results/group77.tsv）
#   - internal evaluation record (2026-12-10) §1（表・群ラベル・n・reads・RLB 窓注記）
#   - internal evaluation record (2026-12-10) §2（旧定義突合 17/17 OK・最大相対差 1.63%）
# 出力 = paper-analysis/figures/output/tableS_metrics77.tex（paper 側 regen_from_lane.py がコピー）
import csv, os, sys

HERE = os.path.dirname(os.path.abspath(__file__))
OUTDIR = os.environ.get("OUTDIR", os.path.join(HERE, "output"))
GROUP77 = os.environ.get("GROUP77_TSV", os.path.join(HERE, "..", "results", "group77.tsv"))
os.makedirs(OUTDIR, exist_ok=True)

TSO_ARM = "trimTSO"   # display label（2026-12-11 scrub: 旧内部 work label（接頭辞付き）はここで display label へ正規化）
def norm_arm(a):
    return TSO_ARM if a.startswith("P_") else a
ARMS = ["none", TSO_ARM, "x10", "x11"]  # 2026-12-10 reframe: 非公開 development arm 列を削除（値は group77.tsv に verbatim 残存）
# 群ラベル・n・reads ＝ internal evaluation record (2026-12-10) §1 表の verbatim（tsv の n_samples/Nreads と突合済み）
GROUPS = [
    ("ourwin", "orig10",  "Original 10 ($n=10$, 1{,}544{,}794 reads)"),
    ("ourwin", "setB",    "Set B ($n=10$, 7{,}075{,}006 reads)"),
    ("ourwin", "unused3", "Never-used 3 ($n=3$, 2{,}102{,}378 reads)"),
    ("ourwin", "neg3",    "Negative controls 3 (fastp arm, 6{,}578 reads)"),
    ("RLBwin", "orig10",  "Original 10"),
    ("RLBwin", "setB",    "Set B"),
    ("RLBwin", "unused3", "Never-used 3"),
    ("RLBwin", "neg3",    "Negative controls 3"),
]

def load():
    cells = {}
    with open(GROUP77) as f:
        rd = csv.DictReader(f, delimiter="\t")
        for r in rd:
            key = (r["window"], r["group"], norm_arm(r["arm"]))
            cells[key] = (r["wavg_window%"], r["wavg_exact13%"], r["wavg_shortonly%"], r["n_samples"], r["Nreads"])
    return cells

def row_label_cells(cells, win, grp):
    out = []
    for arm in ARMS:
        w, e, s, n, N = cells[(win, grp, arm)]
        out.append(f"{w} / {e} / {s}")
    return out

def main():
    cells = load()
    # 群行数の健全性チェック（tsv と突合・数値転記なし）
    for win, grp, _ in GROUPS:
        for arm in ARMS:
            assert (win, grp, arm) in cells, (win, grp, arm)
    L = []
    L.append(r"% 補足 S7 = 内部 3 指標統一表（生成: figures/tableS_metrics77_gen.py）")
    L.append(r"% 転記元 = paperdata/group77.tsv（ext77 群集計・read 加重 wavg）")
    L.append(r"%        + internal evaluation record (2026-12-10) §1（群ラベル・RLB 窓注記）§2（突合 17/17）")
    L.append(r"\begin{table}[htbp]")
    L.append(r"\centering")
    L.append(r"\caption{Internal three-metric unified re-aggregation (the internal evaluation record; read-weighted, both mates; "
             r"window-residual\,/\,exact13\,/\,shortonly in \%). Our-window rows are the group aggregates; "
             r"RLB-window rows are identical across all arms because the internal libraries contain no RLB "
             r"sequence (scoring-window cross-check, not a comparison).}")
    L.append(r"\label{tab:metrics77}")
    L.append(r"\small")
    L.append(r"\begin{tabular}{l" + r"l" * 4 + r"}")
    L.append(r"\hline")
    L.append(r"Group & none & trimTSO & x10 & x11 \\")
    L.append(r"\hline")
    L.append(r"\multicolumn{5}{l}{\textbf{Our window (TSO of the internal libraries)}}\\")
    for win in ("ourwin",):
        for w2, grp, label in [g for g in GROUPS if g[0] == win]:
            vals = row_label_cells(cells, w2, grp)
            L.append(label + " & " + " & ".join(vals) + r" \\")
    L.append(r"\hline")
    L.append(r"\multicolumn{5}{l}{\textbf{RLB window (paper RLB 38\,bp sequence; internal libraries carry no RLB adapter)}}\\")
    for w2, grp, label in [g for g in GROUPS if g[0] == "RLBwin"]:
        vals = row_label_cells(cells, w2, grp)
        L.append(label + " & " + " & ".join(vals) + r" \\")
    L.append(r"\hline")
    L.append(r"\end{tabular}")
    L.append(r"\par")
    L.append(r"\footnotesize Cross-check against the frozen old-definition master table "
             r"(window-residual\% $\equiv$ former res13\%): 17/17 checked cells match, maximum relative "
             r"difference $1.63\%$ (reaggr \S2). The trimTSO-vs-x10 group-weighted ratio is $7.7$--$9.0\times$ on "
r"window-residual\% and $9.2$--$9.5\times$ on exact13\% (reaggr \S1).")
    L.append(r"\end{table}")
    out = os.path.join(OUTDIR, "tableS_metrics77.tex")
    with open(out, "w") as f:
        f.write("\n".join(L) + "\n")
    print("wrote", out)

if __name__ == "__main__":
    sys.exit(main())
