#!/usr/bin/env python3
# 図2（実データ版）= Set B 10 ＋ 未使用 3 ライブラリーの window-residual%
#   サンプルごとの対応のある比較（dumbbell: x10 -> trimTSO）・log スケール。arm x11 は灰色破線で補助。
# 転記元（verbatim・創作禁止）:
#   - データ = metrics77.tsv（ext77 再集計＝
#     internal evaluation record (2026-12-10) §1「per-sample×arm×両窓 = tables/metrics77.tsv（166 行）」）
#     ・window = ourwin の行のみ・列 window_res%・arm ∈ {trimTSO, x10, x11}
#   - サンプル構成（reaggr §0/§1）:
#     Set B 10 ＝ TSO7 共有 ＋ 新規 3。metrics77.tsv では共有 7 は group=orig10 側に、
#     新規 3（S20260307-N_S31 / S20260308-N_S32 / S20260321-N_S45）は group=setB 側に収録
#     （BRIEF の「group ∈ {setB, unused3}」だけでは Set B 10 揃わないため、
#      orig10 のうち陰性対照 3（20220010/11/12・TSO 非含有）を除外して Set B 10 を構成した）。
#     未使用 3 ＝ S20260320-T_S44 / S20260318-T_S42 / S20260299-U_S23（group=unused3）。
#   - 群集計の突合アンカー（reaggr §1）: SetB window x10 1.1935 / trimTSO 0.1551・未使用 3 x10 1.3474 / trimTSO 0.1504
# 出力 = output/fig2_window_residual_persample.{pdf,svg,png}（English・青/オレンジ・Agg）
import os, sys, csv
HERE = os.path.dirname(os.path.abspath(__file__))
TSV = os.environ.get("METRICS77_TSV",
                     os.path.join(HERE, "..", "results", "metrics77.tsv"))
OUTDIR = os.environ.get("OUTDIR", os.path.join(HERE, "output"))

NEG3 = {"20220010_S2", "20220011_S3", "20220012_S4"}   # orig10 群の陰性対照（Set B ではない）
P_ARM = "trimTSO"   # display label（2026-12-11 scrub: 旧内部 work label は tsv 側で置換済み。
                    #   未 scrub コピーでは "P_" 接頭辞の値を同義として正規化する）
def norm_arm(a):
    return P_ARM if a.startswith("P_") else a
ARM_ORDER = ["x10", P_ARM, "x11"]
BLUE, ORANGE, GREY = "#1f77b4", "#ff7f0e", "#7f7f7f"

def load():
    data = {}   # (sample, arm) -> (window_res%, Nreads, group)
    with open(TSV) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if r["window"] != "ourwin":
                continue
            if norm_arm(r["arm"]) not in ARM_ORDER:
                continue
            g = r["group"]
            if g == "orig10":
                if r["sample"] in NEG3:
                    continue
                g = "setB"       # 共有 7 ＝ Set B 10 のメンバー（reaggr §0）
            if g not in ("setB", "unused3"):
                continue
            data[(r["sample"], norm_arm(r["arm"]))] = (float(r["window_res%"]), int(r["Nreads"]), g)
    return data

def main():
    if not os.path.exists(TSV):
        sys.exit("metrics77.tsv not found at " + TSV)
    data = load()
    samples = sorted({s for (s, a) in data},
                     key=lambda s: (0 if any(g == "setB" for (ss, a), (v, n, g) in data.items() if ss == s) else 1, s))
    # 群内で Nreads 降順は使わず、サンプル名ソート（setB → unused3 の順）
    import matplotlib; matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(9.6, 5.2))
    xs = list(range(len(samples)))
    def get(s, arm):
        v = data.get((s, arm))
        return v[0] if v else None
    # x11 補助（灰色破線）
    for i, s in enumerate(samples):
        v = get(s, "x11")
        if v is not None:
            ax.plot([i], [v], marker="_", ms=14, color=GREY, ls="none",
                    markeredgewidth=1.4, zorder=2)
    x11vals = [get(s, "x11") for s in samples]
    ax.plot(xs, x11vals, ls="--", lw=1.0, color=GREY, zorder=1, label="x11 (auxiliary, -O 10 -e 0.05)")
    # 対応付き dumbbell x10 -> trimTSO
    for i, s in enumerate(samples):
        a, b = get(s, "x10"), get(s, P_ARM)
        if a is not None and b is not None:
            ax.plot([i, i], [max(a, b), min(a, b)], color="#b0b0b0", lw=1.2, zorder=1)
    ax.plot(xs, [get(s, "x10") for s in samples], "o", ms=7, color=ORANGE,
            mec="black", mew=0.5, zorder=3, label="cutadapt x10 (-O 13 -e 0.1)")
    ax.plot(xs, [get(s, P_ARM) for s in samples], "s", ms=7, color=BLUE,
            mec="black", mew=0.5, zorder=3, label="trimTSO")
    ax.set_yscale("log")
    ax.set_xticks(xs)
    ax.set_xticklabels([s for s in samples], rotation=55, ha="right", fontsize=7.5)
    ax.set_ylabel("window-residual % (log scale)")
    # 群区切り（見出しはデータ上限の少し上＝タイトル帯とは衝突しない位置）
    n_setB = sum(1 for s in samples if any(g == "setB" for (ss, a), (v, n, g) in data.items() if ss == s))
    ax.axvline(n_setB - 0.5, color="black", lw=0.8, ls=":")
    ymax = max(v for (s, a), (v, n, g) in data.items() if a in ("x10", "x11"))
    yhead = ymax * 1.35
    ax.set_ylim(bottom=ax.get_ylim()[0], top=ymax * 1.9)
    ax.text((n_setB - 1) / 2, yhead, "Set B (n=10)", ha="center",
            va="bottom", fontsize=8.5)
    ax.text(n_setB + (len(samples) - n_setB - 1) / 2, yhead,
            "unused (n=3)", ha="center", va="bottom", fontsize=8.5)
    ax.set_title("Per-sample window-residual: trimTSO vs x10 (paired, ext77 recompute)")
    ax.grid(axis="y", which="both", alpha=0.25, lw=0.6)
    ax.legend(fontsize=8, loc="upper center", bbox_to_anchor=(0.5, -0.28),
              ncol=3, framealpha=0.9)
    fig.tight_layout(rect=(0, 0.02, 1, 1))
    os.makedirs(OUTDIR, exist_ok=True)
    base = os.path.join(OUTDIR, "fig2_window_residual_persample")
    for ext in ("pdf", "svg", "png"):
        fig.savefig(base + "." + ext, dpi=200)
        print("wrote", base + "." + ext)
    # 検証: 群集計突合（reaggr §1 権威値・read 加重）
    def wmean(g, arm):
        num = sum(data[(s, arm)][0] * data[(s, arm)][1] for (s, a), _ in data.items()
                  if a == arm and data[(s, arm)][2] == g)
        den = sum(data[(s, arm)][1] for (s, a), _ in data.items()
                  if a == arm and data[(s, arm)][2] == g)
        return num / den
    print("check SetB x10 %.4f (record 1.1935) / trimTSO %.4f (record 0.1551)" % (wmean("setB", "x10"), wmean("setB", P_ARM)))
    print("check unused3 x10 %.4f (record 1.3474) / trimTSO %.4f (record 0.1504)" % (wmean("unused3", "x10"), wmean("unused3", P_ARM)))
    assert abs(wmean("setB", "x10") - 1.1935) < 0.005
    assert abs(wmean("setB", P_ARM) - 0.1551) < 0.005
    assert abs(wmean("unused3", "x10") - 1.3474) < 0.005
    assert abs(wmean("unused3", P_ARM) - 0.1504) < 0.005
    assert len(samples) == 13, len(samples)
    print("samples:", len(samples), "-> OK (Set B 10 + unused 3)")

if __name__ == "__main__":
    main()
