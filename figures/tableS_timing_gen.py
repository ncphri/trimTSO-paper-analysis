#!/usr/bin/env python3
# 補足表 tableS_timing.tex = 実行時間（主表）＋ kraken2 classified TOST 1 行＋アセンブリ 1 行ずつ要約
# 転記元（verbatim・創作禁止）:
#   - internal evaluation record (2026-12-08)（52 権威値 1.752・3pass 平均 1.753・中央値 1.752・
#     pass 別 1.827/1.680/1.752）
#   - internal evaluation record (2026-12-08)（56 セッション 1.844＝3pass 平均 1.845・中央値 1.847・
#     range 1.760〜1.928・同セッション開発系譜 1.815＝52 値 +3.6%）
#   - internal evaluation record (2026-12-08)（同セッション timing 比 1.016・権威値＝52 の 1.752 方針）
#   - internal evaluation record (2026-12-10) §?（pairfix HCM31 908→16 秒＝約 57 倍・HCM107 22・HCM11 18・
#     CTRL 64→57 同速）
#   - notes/eval_design_20261205.md §5-4（旧 development arm 実測値は internal archive 記録に verbatim 残存）
#   - internal evaluation record (2026-12-07) §1（arm 別 時間 3セット合計・旧 development arm 値は
#     internal archive 記録に verbatim 残存）
#     ＋ 軸2 kraken2 classified（中央値・TOST）＋ 軸5 QUAST auN（m200/m500・10 サンプル平均）
#   - notes/trimTSO_paper_handoff_prompt.txt §2（kraken2 TOST: 85.2863 vs x10 85.2713・+0.0134pp・p 0.0420）
# 2026-12-11 scrub: 内部 development arm 名とその値はこのコメントから削除（値は internal archive に verbatim 残存）。
# 出力 = output/tableS_timing.tex
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
OUTDIR = os.environ.get("OUTDIR", os.path.join(HERE, "output"))

TIME_ROWS = [
    # (item, value, source)
    # 2026-12-10 reframe / 2026-12-11 scrub: 内部 development arm 名・arm 別合計行は削除
    #   （非公開内部版＝数値も列挙しない）。trimTSO 行 ＝ 公開版。2026-12-11 3rd-review m2 対応:
    #   権威値 1.752・別セッション 1.844（同一計時基準）、1.815 ＝ 開発系譜ビルド（公開版と
    #   byte-identical・types S2 注・同一セッション timing 比 1.016×・summary §2.4）＝ 正直ラベル化。
    #   削除行の値は internal evaluation record (2026-12-07) §1・eval_design §5-4（internal archive）に残存。
    ("trimTSO / x10 (authoritative)", "1.752 overall; 3-pass mean 1.753, median 1.752; per-pass 1.827 / 1.680 / 1.752", "internal timing record"),
    ("trimTSO / x10 (separate session)", "1.844 (3-pass mean 1.845, median 1.847, range 1.760--1.928)", "internal timing record"),
    (r"Development-lineage build (output byte-identical to the published build) / x10, same session", r"1.815 ($+3.6\%$ vs the authoritative value; same-session timing ratio 1.016$\times$ vs the trimTSO arm)", "internal timing record"),
    ("pairfix (external, solo)", "HCM31 908\\,s $\\to$ 16\\,s ($\\approx$57$\\times$); HCM107 22\\,s; HCM11 18\\,s; CTRL 64\\,s $\\to$ 57\\,s (same speed)", "published-build pairing fix"),
]
# mastertable 軸5（QUAST auN・10 サンプル平均）＋ 軸2（classified% 中央値）
ASM = [
    ("none", "85.0809", "920.73", "1092.68"),
    ("x7",   "85.2279", "929.32", "1122.66"),
    # 2026-12-11 4th-review M2 対応（内部版・開発ビルドは原稿に出さない）:
    #   開発ビルド行（85.2917 / 935.19 / 1133.87）を削除。この行は cutadapt recipe ではなく、
    #   そのビルドソース・アダプターファイルはアーカイブ未収蔵（＝「full recipes」表記も不可）。
    #   2026-12-11 scrub: 内部ビルド名・ファイル名はコメントから削除。削除行の数値は
    #   internal evaluation record (2026-12-07) §1（internal archive・verbatim）に残存。
    ("x10",  "85.2713", "936.58", "1133.42"),
    ("x11",  "85.2918", "934.09", "1134.22"),
    # 2026-12-10 reframe: development arm 行を削除（値は internal archive mastertable §2/§5 に残存）；
    #   trimTSO 行 ＝ 公開版（byte-identical・types S2 注）として表示。
    ("trimTSO", "85.2863", "937.21", "1135.64"),
]

def main():
    L = []
    L.append(r"% 補足 = 実行時間＋ kraken2 classified（TOST 1 行）＋ アセンブリ要約（1 行/arm）")
    L.append(r"% 転記元 = internal evaluation record (2026-12-08) / speedP.txt / internal evaluation record (2026-12-08)")
    L.append(r"%        + internal evaluation record (2026-12-10) + notes/eval_design_20261205.md S5-4")
    L.append(r"%        + internal evaluation record (2026-12-07) S1/S2(axis2, axis5) + handoff S2")
    L.append(r"% src(2026-12-11 4th-review M2): x7 = cutadapt recipe variant（arms/x7.sh ＝ cutadapt -j 4 -O 13 -e 0.1 -n 3・")
    L.append(r"%   アーカイブ ncphri/trimTSO-paper-analysis に収蔵済み・値は ext47 記録（mastertable §1/§2/§5）。")
    L.append(r"%   A development-build row (85.2917/935.19/1133.87・not a cutadapt recipe; its build source")
    L.append(r"%   and adapter file are not in the archive) was removed from the manuscript per author")
    L.append(r"%   instruction (2026-12-11) = values remain verbatim in the internal archive (mastertable S1).")
    L.append(r"\begin{table}[htbp]")
    L.append(r"\centering")
    L.append(r"\caption{Runtime: trimTSO vs cutadapt x10 (relative factors and absolute anchors).}")
    L.append(r"\label{tab:timing}")
    L.append(r"\small")
    L.append(r"\begin{tabular}{lll}")
    L.append(r"\hline")
    L.append(r"Measurement & Recorded value & Source \\")
    L.append(r"\hline")
    for a, b, c in TIME_ROWS:
        L.append(rf"{a} & {b} & {c} \\")
    L.append(r"\hline")
    L.append(r"\end{tabular}")
    L.append(r"\par\medskip")
    L.append(r"\footnotesize Headline claim: trimTSO is ${\sim}$1.75--1.84$\times$ slower than x10 "
             r"(handoff: ``約 1.75〜1.84 倍''), i.e.\ a small overhead for $-$89.1\% residual; the pairfix "
             r"version additionally removes a quadratic fallback path (908\,s $\to$ 16\,s on HCM31).\end{table}")
    L.append(r"\begin{table}[htbp]")
    L.append(r"\centering")
    L.append(r"\caption{Downstream one-liners per arm (Set B, medians / 10-sample means): kraken2 "
             r"classified\% and megahit$+$QUAST auN. Verbatim from the internal master comparison record (axis 2, axis 5).}")
    L.append(r"\label{tab:timingdown}")
    L.append(r"\small")
    L.append(r"\begin{tabular}{lrrr}")
    L.append(r"\hline")
    L.append(r"Arm & classified\% (median) & QUAST auN ($-$m 200) & QUAST auN ($-$m 500) \\")
    L.append(r"\hline")
    for a, c, u2, u5 in ASM:
        L.append(rf"{a} & {c} & {u2} & {u5} \\")
    L.append(r"\hline")
    L.append(r"\end{tabular}")
    L.append(r"\par\medskip")
    L.append(r"\footnotesize The published trimTSO build reproduces the frozen arm outputs byte-identically "
             r"on representative samples (published-build re-run: 12/12 stream md5 identical; the 63/63 "
             r"md5 cross-check, types \S2 note, compares development-lineage builds). kraken2: trimTSO 85.2863 vs x10 85.2713, median "
             r"diff $+$0.0134\,pp, TOST $\delta = \pm 0.1$\,pp $p = 0.0420$ --- equivalence established, "
             r"superiority not claimed (types \S4 / handoff \S2). Assembly: trimTSO slightly above "
             r"x10/x11 on Total/auN, clearly above none (contigs $-$5.5\%, Largest $+$22\%). x7: a further "
             r"cutadapt recipe variant of the comparator battery (arms/x7.sh); recipe in the analysis "
             r"archive.\end{table}")
    os.makedirs(OUTDIR, exist_ok=True)
    out = os.path.join(OUTDIR, "tableS_timing.tex")
    with open(out, "w") as f:
        f.write("\n".join(L) + "\n")
    print("wrote", out)

if __name__ == "__main__":
    sys.exit(main() or 0)
