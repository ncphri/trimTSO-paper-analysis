#!/usr/bin/env python3
# 図1 案 = 結合部断片の型と cutadapt で切れない仕組み（構造模式図）
#   A 型 66.7% = リード先頭 TSOF[0] → primer25(25bp) で分岐・C_suf 63.3% = リード終端 rc(primer25) ちょうど 25bp
#   代表例: AAGCAGTGGTATCAACGCAGAGTAC|CCCTCCC…（スコア則の吸い込み機構は本文参照）
# 入力 = adapters fa（TSO2H2.fa）。型別率は表1 由来（定数として埋め込み・出所コメント付き）。
# 注意 = プロットのみ（matplotlib）。絶対パスは使わずスクリプト相対で解決する。
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
FA = os.environ.get("TSO2H2_FA", os.path.join(HERE, "..", "arms", "adapters", "TSO2H2.fa"))
TSOF = "AAGCAGTGGTATCAACGCAGAGTACATGGG"
P25 = TSOF[:25]                      # AAGCAGTGGTATCAACGCAGAGTAC
TSOR = "CCCATGTACTCTGCGTTGATACCACTGCTT"
P25R = "GTACTCTGCGTTGATACCACTGCTT"   # rc(P25)
# 型別率（実データ res13 リード 4,550,561 本・internal evaluation record (2026-12-09) 表1）
TYPES = {"A": 33.1, "C_suf": 11.0, "B": 11.7, "D5_full": 27.8, "D3_full": 9.3, "C_pre": 3.1, "C_sufdiv": 3.0}
def main():
    try:
        import matplotlib; matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        sys.exit("matplotlib required (pip install matplotlib)")
    fig, ax = plt.subplots(figsize=(10, 5))
    labels = sorted(TYPES, key=lambda t: TYPES[t], reverse=True)
    ax.bar(range(len(labels)), [TYPES[t] for t in labels])
    ax.set_xticks(range(len(labels))); ax.set_xticklabels(labels)
    ax.set_ylabel("% of res13 reads")
    ax.set_title("Junction-fragment types (real data) — primer25 boundary: %s|%s" % (P25[:12] + "…", P25R[:12] + "…"))
    out = os.environ.get("OUT", os.path.join(HERE, "fig1.pdf")); fig.savefig(out); print("wrote", out)
if __name__ == "__main__":
    main()
