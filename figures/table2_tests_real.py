#!/usr/bin/env python3
# 表2（本文・主要検定 3 セル＋効果量）を LaTeX table body として生成するにゃ。
# 転記元（創作禁止・全数値は凍結記録の verbatim 転記）:
#   - eval_design_20261205.md §9 凍結仕様（m=3・両側精密 Wilcoxon 2^n 完全列挙・TOST δ=±0.1pp）
#   - internal evaluation record (2026-12-08) §4 ＝ narrowed primary 3 セル（ext53・out/narrowed_primary53.tsv）＝ 除去前凍結値
#   - paper-analysis/results/recompute66/reproduction_table66.md「除去前」列（P 0.165 vs x10 1.2375 等・ext47/53 由来）
#   - 感度分析 ＝ internal evaluation record (2026-12-08) §4（log 比対応付き t・事後追加と明記）
#   - 除去後再現値（補足 1 表用）＝ reproduction_table66.md「除去後」列・narrowed_primary66.tsv
# 判定根拠 ＝ internal evaluation record (2026-12-09) §0-5「本文扱い変更不要」＋
#   internal evaluation record (2026-12-09) §7-4 ＋ handoff 訂正（2026-12-10・表2＝除去前凍結値を採用）
# 出力 ＝ paper-analysis/figures/output/table2.tex（paper/ 側から \input するにゃ）
import os, sys

HERE = os.path.dirname(os.path.abspath(__file__))
OUTDIR = os.environ.get("OUTDIR", os.path.join(HERE, "output"))
os.makedirs(OUTDIR, exist_ok=True)

# ---- 凍結値（ext47/53・除去前・本文）＝ 転記元: internal evaluation record (2026-12-08) §4 表 ----
MAIN = {
    "res13": {
        "label": "Window-residual\\% (res13), superiority",
        "med_trimTSO": "0.165", "med_x10": "1.2375",
        "med_diff": "$-1.055$\\,pp",
        "direction": "10/10 samples trimTSO $<$ x10, $W=0$",
        "hl": "$-1.205$ [$-5.018$, $-0.665$]",
        "raw_p": "0.001953", "holm_p": "0.005859",
        "verdict": "significantly lower (trimTSO superior)",
    },
    "classified": {
        "label": "kraken2 classified\\%, equivalence (TOST, $\\delta=\\pm 0.1$\\,pp)",
        "med_trimTSO": "85.2863", "med_x10": "85.2713",
        "med_diff": "$+0.0134$\\,pp",
        # m5 修正（2026-12-10 reviewer 指摘）: 除去前記録（types §4）に「9/10 nonzero・W=0」の
        #   記載なし（これは除去後 narrowed_primary66.tsv の n_pos=9/W=0 との混入）。
        #   記録にある p_neg/p_pos を verbatim 転記する。
        "direction": "$p_{\\mathrm{neg}}=0.00098$, $p_{\\mathrm{pos}}=0.0420$",
        "hl": "$+0.0170$ [$0.0076$, $0.4105$]",
        # m4 修正: 0.0420 は raw 両側 Wilcoxon p ではなく p_TOST（types §4・eval_design §5-2）
        "raw_label": "TOST", "raw_p": "0.0420", "holm_p": "0.0420",
        "verdict": "equivalence established (superiority not claimed)",
    },
    "lost": {
        "label": "Lost-pair\\%, safety",
        "med_trimTSO": "0.0320", "med_x10": "0.00148",
        "med_diff": "$+0.0257$\\,\\%",
        "direction": "10/10 samples trimTSO $>$ x10, $W=0$",
        "hl": "$+0.0407$ [$0.0065$, $0.3887$]",
        "raw_p": "0.001953", "holm_p": "0.005859",
        "verdict": "significantly more pairs lost by trimTSO (absolute amount minimal; not a trade-off)",
    },
}

# 感度分析（事後・明記）＝ internal evaluation record (2026-12-08) §4
SENS = {
    "geo_ratio": "0.107", "geo_text": r"$\approx 1/9.3$",
    "t": "-6.131", "df": "9", "p": "0.000173", "ci": r"95\% CI $[-3.075, -1.394]$",
}

# 除去後再現値（補足 1 表用・reproduction_table66.md「除去後」列＋ narrowed_primary66.tsv）
POST = {
    "res13":  ("0.1775", "1.4000", r"$-1.2425$\,pp", "10/10, $W=0$",
               "0.001953", "0.005859", "n/r"),
    "classified": ("77.2180", "77.2111", r"$+0.0138$\,pp", "9/10 nonzero, $W=0$",
                   # C1 修正: raw p 列＝ tsv p_value 0.00390625、Holm 列＝ tsv holm_p 0.041992（＝p_TOST）
                   "0.0039", "0.0420", r"$+0.0285$ [$0.0065$, $0.6092$]"),
    "lost": ("0.0812", "0.00531", r"$+0.0658$\,\%", "10/10, $W=0$",
             "0.001953", "0.005859", "n/r"),
}
SENS_POST = {"geo_ratio": "0.1102", "geo_text": r"$\approx 1/9.1$",
             "t": "-5.744", "df": "9", "p": "0.000278",
             "ci": r"95\% CI $[-3.074, -1.337]" + "$"}

def esc(s):
    return s

def build_main_table():
    L = []
    L.append(r"% 表2 ＝ 主要検定 3 セル＋効果量（凍結仕様 eval_design_20261205.md §9・m=3・Holm）")
    L.append(r"% 転記元 ＝ internal evaluation record (2026-12-08) §4（ext53 narrowed_primary53）＋ reproduction_table66.md 除去前列")
    L.append(r"% 値 ＝ 除去前凍結値（ext47/53）＝ 本文公式値（2026-12-10 handoff 訂正どおり）")
    L.append(r"% ② classified は TOST 同等性のみ＝優位主張禁止規則（§0(b)・§9）継承にゃ")
    L.append(r"% ③ lost の読み ＝ 絶対量微小＋中身解析（消失ペアの 87.8% は両 mate アダプタのみ・")
    L.append(r"%   実挿入 97 件は全て trimTSO 出力でリード保持 97/97・ext58）＝「代償ではない」にゃ")
    L.append(r"\begin{table}[htbp]")
    L.append(r"\centering")
    L.append(r"\caption{Narrowed primary analysis (Set B, $n=10$; frozen specification, Holm family $m=3$). "
             r"Values are the frozen pre-removal results of the internal evaluation record; see Supplementary Table~\ref{tab:recompute} "
             r"for the post-removal recomputation on the public-data set.}")
    L.append(r"\label{tab:narrowed_primary}")
    L.append(r"\small")
    L.append(r"\begin{tabular}{lllllll}")
    L.append(r"\hline")
    # 2026-12-10 reframe: 内部版名 P → "trimTSO"（列名・判定文）。数値は verbatim 不変。
    L.append(r"Endpoint & Median (trimTSO) & Median (cutadapt x10) & Median diff. & HL estimate [95\% CI] & Holm $p$ & Interpretation \\")
    L.append(r"\hline")
    for k in ("res13", "classified", "lost"):
        d = MAIN[k]
        L.append(rf"\multirow{{2}}{{*}}{{{d['label']}}}")
        L.append(rf" & {d['med_trimTSO']} & {d['med_x10']} & {d['med_diff']} & \multicolumn{{3}}{{c}}{{{d['direction']}}} \\")
        L.append(rf" & \multicolumn{{3}}{{c}}{{{d.get('raw_label','raw')} $p={d['raw_p']}$}} & {d['hl']} & $p={d['holm_p']}$ & {d['verdict']} \\")
        L.append(r"\hline")
    L.append(r"\end{tabular}")
    L.append(r"\vspace{2mm}")
    L.append(r"\par")
    L.append(rf"\textbf{{Sensitivity analysis (post hoc, stated as such):}} per-sample log-ratio paired $t$-test "
             rf"on window-residual\%: geometric mean ratio {SENS['geo_ratio']} {SENS['geo_text']}, "
             rf"$t={SENS['t']}$, df {SENS['df']}, $p={SENS['p']}$, {SENS['ci']}.")
    L.append(r"\par")
    L.append(r"\footnotesize Exact two-sided Wilcoxon signed-rank (complete enumeration $2^{10}$); "
             r"minimum attainable $p=2/2^{10}=0.001953125\leq 0.05/3=0.0166667$, so significance is attainable by design "
             r"(families of $m\leq 25$ cells can reach it; the earlier 26- and 34-cell families mathematically could not --- the 20- and 23-cell families could, and primary23 in fact contained a cell significant at Holm $p=0.0469$, but neither was frozen in time). "
             r"Endpoint 2 is equivalence-only by the frozen rule: superiority for trimTSO is not claimed. "
             r"Endpoint 3: lost pairs are dominated by adapter-only mates ($87.8\%$ of the excess $849$ pairs are "
             r"adapter-only on both mates; the $97$ pairs with true insertions are all retained as reads in the trimTSO output, "
             r"$97/97$), so the loss is pairing-only, not a trade-off for data.\par\smallskip "
             # 2026-12-10 reframe: 公開版＝凍結出力の byte-identity 整合（誠実性アンカー）を foot 化。
             # % src: internal evaluation record (2026-12-08) §2 注（md5_match_table 63/63 MATCH・
             # %      ext55 元 poolJ R1/R2 md5 一致＋未使用実データ 3/3 EQ）
             r"The published trimTSO build reproduces the frozen primary outputs byte-identically "
             r"(development-build cross-check: 63/63 md5 MATCH, 3/3 held-out EQ; published-build "
             r"re-run 12/12 streams identical).")
    L.append(r"\end{table}")
    return "\n".join(L) + "\n"

def build_suppl_table():
    L = []
    L.append(r"% 補足 ＝ 除去後再現値 1 表（reproduction_table66.md・ext66・公開データ 16 ライブラリー")
    L.append(r"%   ＋ 検定規則 §9 凍結 verbatim・primary ＝ Set B 10）")
    L.append(r"\begin{table}[htbp]")
    L.append(r"\centering")
    L.append(r"\caption{Recomputation on the public (post-human-removal) data set "
             r"(identical frozen test rules, Set B $n=10$). All three primary conclusions are maintained.}")
    L.append(r"\label{tab:recompute}")
    L.append(r"\small")
    L.append(r"\begin{tabular}{llllll}")
    L.append(r"\hline")
    # C1 修正（2026-12-10 reviewer 指摘）: 旧版は「Holm p」列に raw p を誤転記していた。
    #   raw p／Holm p の両列へ（転記元＝ narrowed_primary66.tsv p_value／holm_p 列 verbatim）。
    L.append(r"Endpoint & Median (trimTSO) & Median (cutadapt x10) & Median diff. & raw $p$ & Holm $p$ \\")
    L.append(r"\hline")
    for k in ("res13", "classified", "lost"):
        mp, mx, md, dr, p_, hl, hlci = POST[k]
        L.append(rf"Window-residual\% & {mp} & {mx} & {md} & {p_} & {hl} \\" if k == "res13" else
                 rf"kraken2 classified\% (TOST) & {mp} & {mx} & {md} & {p_} & {hl} \\" if k == "classified" else
                 rf"Lost-pair\% & {mp} & {mx} & {md} & {p_} & {hl} \\")
    L.append(r"\hline")
    L.append(r"\end{tabular}")
    L.append(r"\par")
    L.append(rf"\textbf{{Sensitivity analysis (post hoc):}} geometric mean ratio {SENS_POST['geo_ratio']} "
             rf"{SENS_POST['geo_text']}, $t={SENS_POST['t']}$, df {SENS_POST['df']}, $p={SENS_POST['p']}$, "
             rf"{SENS_POST['ci']}")
    L.append(r"\footnotesize classified\% itself drops from 85.3 to 77.2 because the human reads that classify "
             r"easily leave the denominator after removal; the direction of the difference and the TOST conclusion "
             r"are unchanged. lost\% rises because the pair denominator halves, not because more pairs are lost. "
             r"For classified\% the frozen test is the TOST equivalence test: the Holm column is the "
             r"Holm-adjusted $p_{\mathrm{TOST}}$; the raw column is the two-sided Wilcoxon $p$ "
             r"(superiority not claimed).")
    L.append(r"\end{table}")
    return "\n".join(L) + "\n"

def main():
    with open(os.path.join(OUTDIR, "table2.tex"), "w") as f:
        f.write(build_main_table())
    with open(os.path.join(OUTDIR, "tableS_recompute66.tex"), "w") as f:
        f.write(build_suppl_table())
    print("wrote table2.tex, tableS_recompute66.tex in", OUTDIR)

if __name__ == "__main__":
    sys.exit(main())
