#!/usr/bin/env python3
# 補足表 tableS_osweep.tex = -O スイープ（x10 3 行）＋ x11 9 行・3 軸併記
# 転記元（verbatim・創作禁止）:
#   - internal evaluation record (2026-12-08) §1（x10 本番 O13・O5・O9 行＝61 実測）
#   - internal evaluation record (2026-12-09) §1（x11_3axis_combined.tsv 権威表・x11 9 行＋
#     x10 O5/O9/O13・none・trimTSO 行 verbatim）＋ §2/§3（51 倍・19.6 倍・純負性 0→24/33 本）
#   - internal evaluation record (2026-12-09) §2（-O/-e 分離不能注記の指示＝ext71 評価記録）
# 注: ノートに載っていない行（x10 の O6〜O8/O10〜O12 の一部は 61 §1 にあるが、本表は BRIEF
#     指定の「x10 3 行＋x11 9 行」に限定）。k4〜k12 軸は条件非揃い＝ appendix 限定（61 §2）。
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
OUTDIR = os.environ.get("OUTDIR", os.path.join(HERE, "output"))

# x11osweep §1 表 verbatim（列: res13 SetB / res13 元10 / k4-12 SetB / k4-12 元10 / 誤切断 SetB / 誤切断 元10 / 誤切断 非含有3L）
ROWS = [
    ("none",                 "51.1425", "57.3537", "2.254", "2.008", "0 (def.)", "0 (def.)", "0 (def.)"),
    ("x10 O5",               "1.1876",  "1.7631",  "2.314", "1.824", "3.246", "3.574", "0.502 (33/6,578)"),
    ("x10 O9",               "1.1876",  "1.7635",  "2.974", "2.489", "1.651", "1.825", "0.137 (9)"),
    ("x10 O13 (production)", "1.2375",  "1.8092",  "3.196", "2.717", "0.576", "0.614", "0.000 (0)"),
    ("x11 O13",              "3.3101",  "3.4717",  "3.643", "2.941", "0.055", "0.080", "0.000 (0)"),
    ("x11 O12",              "3.2850",  "3.4495",  "3.598", "2.892", "0.369", "0.447", "0.000 (0)"),
    ("x11 O11",              "3.2577",  "3.4162",  "3.510", "2.807", "0.611", "0.714", "0.000 (0)"),
    ("x11 O10 (default)",    "3.2475",  "3.4070",  "3.462", "2.757", "0.816", "0.958", "0.000 (0)"),
    ("x11 O9",               "3.2401",  "3.4006",  "3.375", "2.666", "1.137", "1.332", "0.000 (0)"),
    ("x11 O8",               "3.2401",  "3.4006",  "3.331", "2.626", "1.413", "1.666", "0.000 (0)"),
    ("x11 O7",               "3.2401",  "3.4006",  "3.227", "2.525", "1.701", "1.999", "0.015 (1)"),
    ("x11 O6",               "3.2375",  "3.3997",  "3.062", "2.370", "2.133", "2.447", "0.106 (7)"),
    ("x11 O5",               "3.2351",  "3.3987",  "2.714", "2.009", "2.796", "3.158", "0.365 (24)"),
    ("trimTSO",          "0.1648",  "0.2119",  "3.690", "2.954", "1.207", "1.330", "0.000 (0)"),
]

def main():
    L = []
    L.append(r"% 補足 = -O スイープ（x10 3 行＋ x11 9 行）3 軸併記（生成: figures/tableS_osweep_gen.py）")
    L.append(r"% 転記元 = internal evaluation record (2026-12-09) S1（x11_3axis_combined.tsv・ext63）")
    L.append(r"%   ＋ internal evaluation record (2026-12-08) S1（ext61・x10/none/trimTSO 行は 61 権威出力から併合）")
    L.append(r"% 軸① window-residual%（res13 系: Set B 中央値 / 元10 加重平均）")
    L.append(r"% 軸② k4〜k12 末端短残り%（条件非揃い＝主要比較不使用・appendix 限定・61 S2）")
    L.append(r"% 軸③ クリーンリード（res13 非含有層）誤切断%（保守的指標＝trimTSO 側不利方向）＋純負性 3L（6,578 reads）")
    L.append(r"\begin{table}[htbp]")
    L.append(r"\centering")
    L.append(r"\caption{$-$O sweep sensitivity analysis (cutadapt 4.4, x10 recipe with $-$O swept 5--13; "
             r"x11 $=$ same sweep at $-$e~0.05). Residual, short-tail and mis-trim axes side by side.}")
    L.append(r"\label{tab:osweep}")
    L.append(r"\footnotesize")
    L.append(r"\begin{tabular}{lrrrrrrr}")
    L.append(r"\hline")
    L.append(r"Arm & window-resid.\ (res13) SetB & window-resid.\ orig10 & k4--12 SetB & k4--12 orig10 & misTrim SetB & misTrim orig10 & misTrim TSO-free 3L \\")
    L.append(r"\hline")
    for r in ROWS:
        L.append(rf"{r[0]} & " + " & ".join(r[1:]) + r" \\")
    L.append(r"\hline")
    L.append(r"\end{tabular}")
    L.append(r"\par\medskip")
    L.append(r"\footnotesize \textbf{Readings}（verbatim from 61/63 S2--S3）: "
             r"(i) window-residual is nearly $-$O-insensitive --- x10 band 1.1876--1.2375 (Set B, $+$4.2\% max), "
             r"x11 band 3.2351--3.3101 ($+$2.3\%); the whole x11 band is 2.6--2.8$\times$ worse than the "
             r"x10 band, and the best x11 O5 is still 19.6$\times$ trimTSO (best x10 O5: 7.2$\times$). "
             r"(ii) mis-trim grows as $-$O drops: x10 0.576\%$\to$3.246\% (5.6$\times$), x11 "
             r"0.055\%$\to$2.796\% (\textbf{51}$\times$); on the TSO-free libraries (pure chance cuts): "
             r"x10 O12/13 0 $\to$ O5 33 reads; x11 O8--13 0 $\to$ O5 24 reads; \textbf{trimTSO is pure-negative "
             r"at 0/6,578}. (iii) the k4--12 axis is not comparable across tools (cutadapt is a function "
             r"of $-$O; trimTSO has min-match 10; k4 is a primer-end exposure composition effect --- "
             r"only x10 O5 2.31 $<$ trimTSO 3.69 reflects that effect; k5--12 $\approx$ 0 at O5 in both "
             r"systems), hence appendix-only.\par")
    L.append(r"\textbf{Note}: x10 vs x11 change $-$O and $-$e together, so this comparison cannot "
             r"isolate which parameter produced the difference (frozen note, paperdata S6.2). "
             r"Rows outside this table are not recorded here (per-node values exist only in "
             r"osweep\_3axis.tsv / x11\_3axis\_combined.tsv on .32).\end{table}")
    os.makedirs(OUTDIR, exist_ok=True)
    out = os.path.join(OUTDIR, "tableS_osweep.tex")
    with open(out, "w") as f:
        f.write("\n".join(L) + "\n")
    print("wrote", out)

if __name__ == "__main__":
    sys.exit(main() or 0)
