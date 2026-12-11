#!/usr/bin/env python3
# 図1（実データ版）= 2 パネル模式図:
#  (a) 結合部断片の型（SMART-9N 構造）: A 型 = リード先頭 TSOF[:25]（primer25・25bp）→ 途中で
#      配列が分岐 → ゲノム（66.7% = 1,039,577/1,559,200 本が分岐位置ちょうど 25bp）。
#      C_suf 型 = ゲノム → リード終端に rc(primer25) 25bp（63.3% = 360,087/569,225 本がちょうど
#      25bp・strand 9,024/9,025 が rc(primer25) 側）。
#      代表例 `AAGCAGTGGTATCAACGCAGAGTAC|CCCTCCC…` = primer25 直後に non-templated C + ゲノム
#      = SMART-9N テンプレートスイッチ構造。
#  (b) cutadapt（x10: -O 13 -e 0.1）で切れない仕組み + 結果コールアウト。
# 転記元（数値は verbatim・創作禁止）:
#   - internal evaluation record (2026-12-08) §4・§5（A 型 66.7%・C_suf 63.3%・strand 9,024/9,025・
#     代表例配列・primer25 境界・branch 後平均 199bp/前 158bp）
#   - internal evaluation record (2026-12-04) §3(a)（5' 側: cutadapt の 5' アダプタはアダプタ後半が
#     リード先頭にある場合しか切れず、アダプタ前半 TSOF[:k] が先頭で途中（実データ 18〜21bp・
#     構造由来は 25bp 境界）で分かれる型は誤差扱いで切れない。X 記法・アンカー・許容誤差
#     いずれでも原理的に到達不可）
#   - internal evaluation record (2026-12-04) §3(b)（3' 側対称機構: cutadapt の 3' アダプタはアダプタ
#     先頭の欠損を誤差として数え、-e 0.1 では 25bp 中 2 超の欠損は不可 → P25R 先頭 6〜17bp
#     欠け型は切れない）
#   - internal evaluation record (2026-12-07) §2（2 段処理 x10 → 5' のみ -O 8 でも 16,378 本生存・
#     追加 -O 8 で消えるのは 6.0% のみ（1,054/17,432））
#   - internal evaluation record (2026-12-08) §2/§3（16,378 内訳 A 72.21%/B 27.68%/D5_full 0.10%・
#     trimTSO 除去 16,378/16,378 = 100.00%（リード保持・断片のみ除去）・終端結合部断片 x10 91,796 →
#     P 0 本・res13 総残存 105,664 → 11,481（−89.1%））
#   - arms/adapters/TSO2H2.fa（TSOF/TSOR/PRIMER_FWD25・本スクリプトで照合）
# 出力 = output/fig1_junction_types.{pdf,svg,png}（English ラベル・青/オレンジ＝色覚配慮・Agg）
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
FA = os.environ.get("TSO2H2_FA", os.path.join(HERE, "..", "arms", "adapters", "TSO2H2.fa"))
OUTDIR = os.environ.get("OUTDIR", os.path.join(HERE, "output"))

TSOF  = "AAGCAGTGGTATCAACGCAGAGTACATGGG"          # 30mer（TSO_fwd）
TSOR  = "CCCATGTACTCTGCGTTGATACCACTGCTT"          # TSO_RC
P25   = TSOF[:25]                                  # AAGCAGTGGTATCAACGCAGAGTAC（PRIMER_FWD25）
def rc(s):
    return s[::-1].translate(str.maketrans("ACGT", "TGCA"))
P25R  = rc(P25)                                    # GTACTCTGCGTTGATACCACTGCTT = TSOR[5:30]

def check_fa():
    seqs = {}
    name = None
    for line in open(FA):
        line = line.strip()
        if line.startswith(">"):
            name = line[1:]; seqs[name] = ""
        elif name:
            seqs[name] += line
    assert seqs.get("TSO_fwd") == TSOF, "TSOF mismatch vs TSO2H2.fa"
    assert seqs.get("TSO_RC") == TSOR, "TSOR mismatch vs TSO2H2.fa"
    assert seqs.get("PRIMER_FWD25") == P25, "primer25 mismatch vs TSO2H2.fa"
    assert P25R == TSOR[5:30], "rc(primer25) != TSOR[5:30]"

# ---- 転記数値（verbatim）----
A_BRANCH_N, A_TOTAL_N   = 1_039_577, 1_559_200     # smart9n §4: 66.7% がちょうど 25bp 境界
C_END_N,    C_TOTAL_N   = 360_087,   569_225       # smart9n §4: 63.3% がちょうど 25bp
C_STRAND_RC, C_STRAND_TOT = 9_024, 9_025           # smart9n §4
SURV = "16,378 (A 72.21% / B 27.68% / D5_full 0.10%)"   # types §3・summary §2
BLUE, ORANGE, GREY = "#1f77b4", "#ff7f0e", "#7f7f7f"

def seg(ax, x0, w, y, color, label=None, hatch=None, alpha=1.0):
    import matplotlib.patches as mp
    ax.add_patch(mp.FancyBboxPatch((x0, y), w, 0.52, boxstyle="round,pad=0.01,rounding_size=0.06",
                                   linewidth=0.8, edgecolor="black", facecolor=color,
                                   hatch=hatch, alpha=alpha))
    if label:
        ax.text(x0 + w/2, y + 0.26, label, ha="center", va="center", fontsize=7.5)

def main():
    check_fa()
    import matplotlib; matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, (axA, axB) = plt.subplots(2, 1, figsize=(9.2, 7.6))
    for ax in (axA, axB):
        ax.set_xlim(0, 100); ax.axis("off")

    # ---------------- panel (a) ----------------
    axA.set_ylim(-0.4, 7.4)
    axA.text(0, 7.0, "(a) Junction-fragment types (SMART-9N structure, real data)",
             fontsize=11, fontweight="bold")
    # --- A type ---
    y = 5.6
    axA.text(0, y + 1.15, "Type A (p5_prediv): read starts with primer25 = TSOF[0:25], then branches to genome",
             fontsize=8.6)
    seg(axA, 0, 25, y, BLUE,  "primer25 (25 bp)")
    axA.plot([25, 25], [y - 0.25, y + 0.25], color="black", lw=1.2)
    seg(axA, 25, 45, y, ORANGE, "genome")
    axA.annotate("", xy=(78, y + 0.26), xytext=(70, y + 0.26),
                 arrowprops=dict(arrowstyle="-|>", lw=1.0))
    axA.text(79, y + 0.26, "…", fontsize=10, va="center")
    axA.text(0, y - 0.55,
             "66.7%% (1,039,577 / 1,559,200) break exactly at 25 bp (primer25 boundary); "
             "mean 199 bp of genome after the branch (99.75%% >= 30 bp)  [smart9n S4]" % (),
             fontsize=7.4, color=GREY)
    axA.text(0, y - 1.05,
             r"representative:  %s|CCCTCCC$\dots$  = primer25 + non-templated C + genome" % P25,
             fontsize=7.6, family="monospace")
    # --- C_suf type ---
    y = 2.2
    axA.text(0, y + 1.15, "Type C_suf (p3_suf): genome, then read ends with rc(primer25) = TSOR[5:30]",
             fontsize=8.6)
    seg(axA, 15, 45, y, ORANGE, "genome")
    axA.text(14.3, y + 0.26, "…", fontsize=10, va="center", ha="right")
    seg(axA, 60, 25, y, BLUE,  "rc(primer25) (25 bp)")
    axA.plot([60, 60], [y - 0.25, y + 0.25], color="black", lw=1.2)
    axA.text(0, y - 0.55,
             "63.3%% (360,087 / 569,225) end exactly at 25 bp; strand: 9,024 / 9,025 on the "
             "rc(primer25) side; mean 158 bp of genome before it  [smart9n S4]" % (),
             fontsize=7.4, color=GREY)
    axA.text(0, y - 1.05,
             "TSOF = %s (30mer)   TSOR = %s" % (TSOF, TSOR),
             fontsize=7.0, family="monospace", color=GREY)
    axA.text(0, y - 1.5,
             "primer25 = TSOF[0:25]   rc(primer25) = %s = TSOR[5:30]  (verified against TSO2H2.fa)" % P25R,
             fontsize=7.0, family="monospace", color=GREY)

    # ---------------- panel (b) ----------------
    axB.set_ylim(-0.4, 8.6)
    axB.text(0, 8.25, "(b) Why cutadapt (x10: -O 13 -e 0.1) cannot cut these fragments",
             fontsize=11, fontweight="bold")
    # 5' side schematic
    y = 6.7
    axB.text(0, y + 1.0,
             "5' side: cutadapt's 5' adapter only cuts when the adapter BACK half sits at the read start.",
             fontsize=8.4)
    seg(axB, 0, 20, y, BLUE, "TSOF[:k]", alpha=0.85)
    axB.plot([20, 20], [y - 0.25, y + 0.25], color="black", lw=1.2)
    seg(axB, 20, 30, y, ORANGE, "genome (diverged)")
    axB.text(52, y + 0.26,
             "front half only, then branch (real data: k = 18-21; structural boundary: 25)\n"
             "treated as mismatch/error -> not cut; unreachable by X-notation, anchored\n"
             "or tolerance settings alike  [x10 S3(a)]",
             fontsize=7.3, va="center", color=GREY)
    # 3' side schematic
    y = 4.6
    axB.text(0, y + 1.0,
             "3' side (symmetric mechanism): missing adapter front is counted as error by -e.",
             fontsize=8.4)
    seg(axB, 0, 30, y, ORANGE, "genome")
    seg(axB, 30, 19, y, BLUE, "P25R tail", alpha=0.85)
    import matplotlib.patches as mp
    axB.add_patch(mp.Rectangle((30, y), 6, 0.52, fill=False,
                               edgecolor="red", lw=1.1, linestyle="--"))
    axB.text(52, y + 0.26,
             "P25R missing its first 6-17 bp: -e 0.1 allows <= 2 errors in 25 bp,\n"
             "so a loss > 2 is never accepted -> not cut  [x10 S3(b)]",
             fontsize=7.3, va="center", color=GREY)
    # scoring-rule headline
    axB.text(0, 3.1,
             "Scoring rule: the adapter remainder cannot be explained within the error budget "
             "(-e 0.1), so the correct short match is never selected.",
             fontsize=8.4, fontweight="bold", color="#8c2d04")
    # result callout
    box = dict(boxstyle="round,pad=0.45", fc="#f2f6fb", ec=BLUE, lw=1.0)
    axB.text(0, 0.35,
             "Result (real data, orig10 1,544,794 reads):\n"
             "- Even the 2-pass boost (x10 -> 5'-only -O 8) leaves  %s  surviving;\n"
             "  the extra -O 8 removes only 6.0%% (1,054 / 17,432)  [summary 20261207 S2]\n"
             "- trimTSO removes 16,378 / 16,378 = 100.00%% of them (reads kept, junction\n"
             "  fragment only removed)  [types S3]\n"
             "- Terminal junction fragments: x10 91,796 -> trimTSO 0; total window-residual (res13) residual\n"
             "  105,664 -> 11,481 (-89.1%%)  [types S2/§5]" % SURV,
             fontsize=7.8, va="bottom", bbox=box, family="monospace")

    fig.tight_layout()
    os.makedirs(OUTDIR, exist_ok=True)
    base = os.path.join(OUTDIR, "fig1_junction_types")
    for ext in ("pdf", "svg", "png"):
        fig.savefig(base + "." + ext, dpi=200)
        print("wrote", base + "." + ext)

if __name__ == "__main__":
    main()
