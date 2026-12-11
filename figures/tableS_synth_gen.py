#!/usr/bin/env python3
# 補足表 tableS_synth.tex = 合成データ型別精度（overall を主・型別は内訳）
#   新基準 combined% を主・旧基準 exact% は括弧併記。
# 転記元（verbatim・創作禁止）:
#   - internal evaluation record (2026-12-09) §2（overall 主表・B 型内訳・「合成データでの改善は
#     主張に使わない」・a0 分解 over 7,824 = 判別不能 7,467 + 真の過切 357・残存 453・
#     修復 7,371 = 判別不能側のみ）
#   - internal evaluation record (2026-12-08) §3.1/§3.2/§3.3（3 pool 別の完全な記録値・列順は
#     内部 archive 記録を参照＝公開スクリプトには内部 arm 名を置かない）＋ §4（a0 分解内訳）
# 出力 = output/tableS_synth.tex
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
OUTDIR = os.environ.get("OUTDIR", os.path.join(HERE, "output"))

# scoreuniform §3.3（overall・新基準(旧基準) verbatim）
# 2026-12-10 reframe / 2026-12-11 scrub: 非公開 development arm の列は削除（値は internal archive の
# scoreuniform 記録に verbatim 残存）。残る列 = x10 / x11 / trimTSO（公開版・md5 整合 types S2 注）。
OVERALL = [
    ("poolJ",  "37.10 (36.02)", "44.03 (42.87)", "83.23 (70.92)"),
    ("poolJ2", "37.11 (36.09)", "43.99 (42.89)", "83.22 (70.91)"),
    ("poolJ3", "37.17 (36.08)", "44.02 (42.84)", "83.20 (70.81)"),
]
# scoreuniform §3.1（B 型 B_p5_suf・新基準(旧基準) verbatim）
BTYPE = [
    ("poolJ",  "87.19 (87.08)", "98.37 (98.26)", "98.63 (98.26)"),
    ("poolJ2", "87.16 (87.05)", "98.26 (98.15)", "98.50 (98.14)"),
    ("poolJ3", "87.09 (87.00)", "98.23 (98.14)", "98.52 (98.12)"),
]
# scoreuniform §3.2（8 型全列・poolJ 原版 verbatim）
ALL8 = [
    ("A\\_p5\\_prediv", "8.89 (6.89)",  "9.73 (7.52)",  "98.58 (73.11)"),
    ("B\\_p5\\_suf",    "87.19 (87.08)","98.37 (98.26)","98.63 (98.26)"),
    ("C\\_pre\\_p3",    "46.87 (46.83)","61.56 (61.49)","63.15 (61.49)"),
    ("C\\_suf\\_p3",    "6.01 (3.70)",  "6.53 (4.08)",  "83.98 (61.95)"),
    ("D3\\_P25R",       "87.95 (87.90)","97.50 (97.45)","98.85 (72.30)"),
    ("D3\\_full",       "100.00 (100.00)","100.00 (100.00)","100.00 (100.00)"),
    ("D5\\_P25",        "87.72 (87.62)","97.35 (97.25)","98.55 (69.20)"),
    ("D5\\_full",       "100.00 (100.00)","100.00 (100.00)","99.95 (99.95)"),
]
COLS = "x10 & x11 & trimTSO"

def rows(tab):
    return [rf"{r[0]} & " + " & ".join(r[1:]) + r" \\" for r in tab]

def main():
    L = []
    L.append(r"% 補足 = 合成データ型別精度（overall 主・型別内訳・新基準 combined% 主／旧基準 exact% 括弧）")
    L.append(r"% 転記元 = internal evaluation record (2026-12-09) S2 + internal evaluation record (2026-12-08) S3.1/S3.2/S3.3/S4")
    L.append(r"% 基準（scoreuniform S0）: 新基準 combined% = 位置正解＋判別不能（microhomology）許容／旧基準 exact% = 位置正解のみ・view レベル")
    L.append(r"\begin{table}[htbp]")
    L.append(r"\centering")
    L.append(r"\caption{Synthetic junction-fragment accuracy (poolJ series, 156{,}000 pairs per pool, "
             r"truth-based scoring). New criterion combined\% (old criterion exact\% in parentheses). "
             r"Overall is primary; per-type values are a breakdown.}")
    L.append(r"\label{tab:synth}")
    L.append(r"\small")
    L.append(r"\textbf{(a) Overall}（新基準(旧基準)・3 pool）:\\[2pt]")
    L.append(r"\begin{tabular}{l" + "r"*3 + r"}")
    L.append(r"\hline")
    L.append(r"Pool & " + COLS + r" \\")
    L.append(r"\hline")
    L += rows(OVERALL)
    L.append(r"\hline")
    L.append(r"\end{tabular}")
    L.append(r"\par\medskip")
    L.append(r"\textbf{(b) B-type (B\_p5\_suf) breakdown}:\\[2pt]")
    L.append(r"\begin{tabular}{l" + "r"*3 + r"}")
    L.append(r"\hline")
    L.append(r"Pool & " + COLS + r" \\")
    L.append(r"\hline")
    L += rows(BTYPE)
    L.append(r"\hline")
    L.append(r"\end{tabular}")
    L.append(r"\par\medskip")
    L.append(r"\textbf{(c) All 8 types (poolJ original)}:\\[2pt]")
    L.append(r"\begin{tabular}{l" + "r"*3 + r"}")
    L.append(r"\hline")
    L.append(r"Type & " + COLS + r" \\")
    L.append(r"\hline")
    L += rows(ALL8)
    L.append(r"\hline")
    L.append(r"\end{tabular}")
    L.append(r"\par\medskip")
    # 2026-12-10 reframe: development 版同士の比較主張を削除。
    #   順序・数値は公開版 trimTSO 列の値のみで記述（md5 整合 types S2 注）。
    #   削除した development 版の値は internal archive（scoreuniform S3.1-S3.3/S4・group77.tsv）に verbatim 残存。
    L.append(r"\footnotesize \textbf{Claim restriction}: no improvement claim is made from the synthetic "
             r"data --- the new-criterion ordering is trimTSO (83.23) $>$ x11 (44.03) $>$ x10 (37.10) "
             r"(the internal synthetic-evaluation record), and the synthetic pool only characterises typing "
             r"accuracy and the over-trim mechanism (not an improvement claim). x11 has the best single B-type value among the cutadapt recipes "
             r"(98.37) but is far below trimTSO overall --- reading per-type alone would be misleading, "
             r"hence overall-first.\par")
    L.append(r"\textbf{Over-trim decomposition (B-type, pair level, internal evaluation record)}: "
             r"trimTSO remaining over-trims $=$ 453 $=$ indistinguishable 96 $+$ true over-trim 357; "
             r"the 357 true over-trims (deep microhomology, dist sets identical across the evaluated "
             r"settings) remain unfixed.")
    L.append(r"\end{table}")
    os.makedirs(OUTDIR, exist_ok=True)
    out = os.path.join(OUTDIR, "tableS_synth.tex")
    with open(out, "w") as f:
        f.write("\n".join(L) + "\n")
    print("wrote", out)

if __name__ == "__main__":
    sys.exit(main() or 0)
