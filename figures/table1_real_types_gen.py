#!/usr/bin/env python3
# 表1（実データ版）= 実データの型別割合と trimTSO/x10 残存数 → output/table1.tex
# 転記元（全数値 verbatim・創作禁止）:
#   - internal evaluation record (2026-12-08) §1（res13 リード 4,550,561 ＝ 全リード 52.79% の型別内訳）
#   - internal evaluation record (2026-12-08) §2（アーム別終端結合部断片残存・x10 残存の型別 orig/setB・
#     res13 総残存 x10 105,664 → trimTSO 11,481）
#   - internal evaluation record (2026-12-08) §3（16,378 本内訳・trimTSO 除去 100.00%・断片後続内訳）
# 注: 数字の再計算はせず、記録された文字列をそのまま表に流し込む。
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
OUTDIR = os.environ.get("OUTDIR", os.path.join(HERE, "output"))

# ---- §1 型別割合（types §1 表 verbatim）----
PREV = [  # (type, n, %res13, %all)
    ("A (p5\\_prediv)", "1,507,140", "33.12", "17.48"),
    ("B (p5\\_suf)",    "529,914",  "11.65", "6.15"),
    ("D5\\_full",       "1,264,470","27.79", "14.67"),
    ("C\\_suf (p3\\_suf)",   "500,950", "11.01", "5.81"),
    ("C\\_pre (p3\\_pre)",   "141,487", "3.11",  "1.64"),
    ("C\\_sufdiv",      "136,665",  "3.00",  "1.59"),
    ("D3\\_full",       "423,483",  "9.31",  "4.91"),
]
# ---- §2 x10 残存の型別（orig/setB %・types §2 verbatim）----
X10_MIX = [("A", "44.3", "43.6"), ("B", "19.3", "15.6"), ("C\\_suf", "14.1", "18.8")]
# ---- §2 終端結合部断片（at_5p + at_3p）残存（types §2 表 verbatim）----
TERM = [
    ("x10",  "23,062", "68,734", "91,796",  "105,664"),
    ("x11",  "47,240", "228,549","275,789", "294,164"),
    # 2026-12-10 reframe: 旧内部 development arm の行は削除（非公開内部版＝数値も列挙しない）。
    #   削除行の値は archive 側（ext53 types 表・group77.tsv）に verbatim 残存。
    ("trimTSO","0","0","0","11,481"),
]
# ---- §3 16,378 本内訳（types §3 表 verbatim）----
SURV16 = [
    ("A (p5\\_prediv)", "11,827", "72.21", "11,827", "100.00"),
    ("B (p5\\_suf)",    "4,534",  "27.68", "4,534",  "100.00"),
    ("D5\\_full",       "17",     "0.10",  "17",     "100.00"),
]
DOWNSTREAM = "diverged\\_mid 15,855 (96.8\\%) / adapter\\_only 235 / next\\_TSO 209 / other\\_insert 52 / genome 27 / polyA 0"

def main():
    L = []
    L.append(r"% 表1 = 実データの型別割合と trimTSO/x10 残存数（生成: figures/table1_real_types_gen.py）")
    L.append(r"% 転記元 = internal evaluation record (2026-12-08) S1/S2/S3（ext53・全数値 verbatim）")
    L.append(r"% trimTSO 列 ＝ 凍結 development 出力（公開版との byte-identity 整合: ext54/55 md5 一致・types S2 注）")
    L.append(r"\begin{table}[htbp]")
    L.append(r"\centering")
    L.append(r"\caption{Junction-fragment types in the real data (orig10 + Set~B, 8{,}619{,}800 reads) "
             r"and residuals per arm (verbatim from the internal evaluation record).}")
    L.append(r"\label{tab:real_types}")
    L.append(r"\small")
    # (a) prevalence
    L.append(r"\textbf{(a) Type prevalence among window-residual reads (formerly res13)} (4{,}550{,}561 reads = 52.79\% of all reads; none arm, first-hit classification):\\[2pt]")
    L.append(r"\begin{tabular}{lrrr}")
    L.append(r"\hline")
    L.append(r"Type & $n$ & \% of window-res. & \% of all reads \\")
    L.append(r"\hline")
    for t, n, p1, p2 in PREV:
        L.append(rf"{t} & {n} & {p1} & {p2} \\")
    L.append(r"\hline")
    L.append(r"\end{tabular}")
    L.append(r"\par\medskip")
    # (b) terminal junction residuals by arm
    L.append(r"\textbf{(b) Terminal junction fragments (at\_5p + at\_3p) surviving per arm} and total window-residual (res13) residual:\\[2pt]")
    L.append(r"\begin{tabular}{lrrrr}")
    L.append(r"\hline")
    L.append(r"Arm & orig10 & Set B & total & window-resid. total residual \\")
    L.append(r"\hline")
    for a, o, s, tot, res in TERM:
        L.append(rf"{a} & {o} & {s} & {tot} & {res} \\")
    L.append(r"\hline")
    L.append(r"\end{tabular}")
    L.append(r"\par\medskip")
    # (c) x10 residual mix + 16378
    L.append(r"\textbf{(c) Type mix of the x10 residual} (orig10 / Set B, \%)： "
             + r"; ".join(rf"{t} {o}\,/\,{s}" for t, o, s in X10_MIX)
             + r"（A + C\_suf $\approx 60\%$）\par\smallskip")
    L.append(r"\textbf{(d) The 16{,}378 reads surviving the 2-pass boost} (x10 $\to$ 5'-only $-$O~8; orig10, 1{,}544{,}794 reads):\\[2pt]")
    L.append(r"\begin{tabular}{lrrrr}")
    L.append(r"\hline")
    L.append(r"Type & $n$ & share (\%) & removed by trimTSO & removal (\%) \\")
    L.append(r"\hline")
    for t, n, sh, rm, rp in SURV16:
        L.append(rf"{t} & {n} & {sh} & {rm} & {rp} \\")
    L.append(r"\hline")
    L.append(r"Total & 16,378 & 100 & 16,378 & 100.00 \\")
    L.append(r"\hline")
    L.append(r"\end{tabular}")
    L.append(r"\par\smallskip")
    L.append(r"Fragment downstream: " + DOWNSTREAM + r".")
    L.append(r"\footnotesize trimTSO removes 16{,}378/16{,}378 = 100.00\% (reads kept, junction fragment only removed). "
             r"Total window-residual residual drops from 105{,}664 (x10) to 11{,}481 (trimTSO), $-89.1\%$. "
             r"Development-build arms are not tabulated (internal iterations; the published build reproduces "
             r"the frozen outputs byte-identically on representative samples, 12/12 stream md5; the 63/63 cross-check in the internal evaluation records is a development-build lineage comparison).")
    L.append(r"\end{table}")
    os.makedirs(OUTDIR, exist_ok=True)
    out = os.path.join(OUTDIR, "table1.tex")
    with open(out, "w") as f:
        f.write("\n".join(L) + "\n")
    print("wrote", out)

if __name__ == "__main__":
    sys.exit(main() or 0)
