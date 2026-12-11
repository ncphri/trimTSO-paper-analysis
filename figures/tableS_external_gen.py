#!/usr/bin/env python3
# 補足表 tableS_external.tex = 外部検証（全 arm 比較表＋3 指標表＋exact13 比要約＋独立性 metadata
#   ＋誤切断上界・リード長分布・ONT 約 2 倍機構のノート）
# 転記元（verbatim・創作禁止）:
#   - paper-analysis/results/external/ext71/score/comparison9.tsv（63 行＝7 サンプル×全 arm）
#   - paper-analysis/results/external/ext72/metrics3.tsv・ratio3.tsv（3 指標統一・ext72）
#   - paper-analysis/results/external/ext73/independence73.tsv（独立性 metadata・ext73）
#   - internal evaluation record (2026-12-10) §3.1/§3.2（CTRL 誤切断 0.0019〜0.0028%・真の誤切断上界
#     HCM31 0.044%・RVA100s 0.19%・92.8〜95.4%＝10〜12bp RLB 末端断片・長分布 −1.4〜−9.8bp）
#   - internal evaluation record (2026-12-10) 結論（basecaller アダプタ除去済み・5' 端 TSO 末尾 8bp
#     AACATGGG・3' 端 27bp スタブ TSOR[0:27] flush 15.9%・27bp スタブ両 arm 同様に切る
#     48.9%→0.14/0.27%・比 10〜165 倍→1.9〜2.0 倍）
#   - internal evaluation record (2026-12-09) §6（表の位置づけ・HCM/RVA 分離・先頭 100 万ペア注記）
# 出力 = output/tableS_external.tex
import os, sys, csv
HERE = os.path.dirname(os.path.abspath(__file__))
OUTDIR = os.environ.get("OUTDIR", os.path.join(HERE, "output"))
RES = os.path.join(HERE, "..", "results", "external")

def _run_dir(tag):
    """Resolve a run directory by suffix (display name `ext<tag>` first)."""
    p = os.path.join(RES, "ext" + tag)
    if os.path.isdir(p):
        return p
    for d in sorted(os.listdir(RES)):
        if d.endswith("_" + tag) and os.path.isdir(os.path.join(RES, d)):
            return os.path.join(RES, d)
    return p

CMP9  = os.path.join(_run_dir("71"), "score", "comparison9.tsv")
MET3  = os.path.join(_run_dir("72"), "metrics3.tsv")
RAT3  = os.path.join(_run_dir("72"), "ratio3.tsv")
IND73 = os.path.join(_run_dir("73"), "independence73.tsv")

def esc(s):
    s = s.replace("\u672a\u5b9f\u884c", "not run")  # 2026-12-11 scrub: data-record English display
    for a, b in [("\\", r"\textbackslash{}"), ("_", r"\_"), ("%", r"\%"), ("&", r"\&"),
                 ("#", r"\#"), ("$", r"\$")]:
        s = s.replace(a, b)
    return s

# 2026-12-10 reframe / 2026-12-11 scrub: 内部 work arm ラベル → 論文上の一般名。
#   旧内部ラベル（"P_" 接頭辞＋窓/対照の后缀）はここで一般名へ正規化（本スクリプトに内部名を置かない）。
#   非公開 development arm の行は削除（tsv 側の値は comparison9.tsv / metrics3.tsv に verbatim 残存）。
DROP_ARMS = {"E", "redacted"}

def arm_label(a):
    if a.startswith("P_"):
        if "RLB" in a:
            return "trimTSO (RLB window)"
        if "NEB" in a:
            return "trimTSO (NEB control)"
        return "trimTSO"
    return a

def read_tsv(p):
    with open(p) as f:
        return [l.rstrip("\n").split("\t") for l in f if l.strip() and not l.startswith("#")]

def main():
    L = []
    L.append(r"% 補足 = 外部検証（生成: figures/tableS_external_gen.py・tsv からの機械整形＝転記のみ）")
    L.append(r"% 転記元 = results/external/ext71/score/comparison9.tsv（63 行）")
    L.append(r"%        + results/external/ext72/{metrics3,ratio3}.tsv（ext72 3 指標統一）")
    L.append(r"%        + results/external/ext73/independence73.tsv（ext73 独立性）")
    L.append(r"%        + internal evaluation record (2026-12-10) S3（誤切断上界・長分布）")
    L.append(r"%        + internal evaluation record (2026-12-10)（ONT 約 2 倍機構）")
    L.append(r"%        + internal evaluation record (2026-12-09) S6（位置づけ・HCM/RVA 分離）")
    L.append(r"% 注: HCM107/HCM11 ＝ 先頭 100 万ペア部分解析（basis=sub1m）＝ 全量と区別。RVA ＝ 単端 ONT。")

    # ---- (a) full-arm comparison table ----
    rows = read_tsv(CMP9)
    hdr, rows = rows[0], rows[1:]
    L.append(r"\begin{table}[htbp]\centering")
    L.append(r"\caption{External validation, 8-arm window-residual comparison (RLB $=$ paper RLB "
             r"adapter set; our $=$ TSO2H2 set; values in \%, R1/R2). Verbatim from ext71 "
             r"comparison9.tsv; internal development-arm rows removed \textemdash\ 56 of 63 shown.}")
    L.append(r"\label{tab:ext8arm}")
    L.append(r"\footnotesize")
    L.append(r"\begin{tabular}{lllrrrrr}")
    L.append(r"\hline")
    L.append(r"Sample & basis & arm & RLBwin R1 & RLBwin R2 & ourwin R1 & ourwin R2 & src \\")
    L.append(r"\hline")
    rows = [r for r in rows if r[2] not in DROP_ARMS]
    for r in rows:
        cells = list(r); cells[2] = arm_label(r[2])
        L.append(" & ".join(esc(c) for c in cells) + r" \\")
    L.append(r"\hline")
    L.append(r"\end{tabular}")
    L.append(r"\end{table}")

    # ---- (b) 3-metric table (external, ourwin+RLBwin from metrics3) ----
    m3 = read_tsv(MET3)
    m3h, m3 = m3[0], m3[1:]
    L.append(r"\begin{table}[htbp]\centering")
    L.append(r"\caption{External validation, unified 3-metric residuals "
             r"(window-residual / exact13 / shortonly, \%). Verbatim from ext72 metrics3.tsv.}")
    L.append(r"\label{tab:ext3metrics}")
    L.append(r"\footnotesize")
    L.append(r"\begin{tabular}{llllrrrrr}")
    L.append(r"\hline")
    L.append(r"Window & group & sample & basis & arm & reads & window-res\% & exact13\% & shortonly\% \\")
    L.append(r"\hline")
    idx = {name: i for i, name in enumerate(m3h)}
    for r in m3:
        if r[idx["arm"]] in DROP_ARMS:
            continue
        cells = [r[idx["window"]], r[idx["group"]], r[idx["sample"]], r[idx["basis"]],
                 arm_label(r[idx["arm"]]), r[idx["Nreads"]], r[idx["window_res%"]], r[idx["exact13%"]], r[idx["shortonly%"]]]
        L.append(" & ".join(esc(c) for c in cells) + r" \\")
    L.append(r"\hline")
    L.append(r"\end{tabular}")
    L.append(r"\end{table}")

    # ---- (c) ratio table + exact13 summary ----
    r3 = read_tsv(RAT3)
    ext = [r for r in r3[1:] if r[0] == "RLBwin"]
    inte = [r for r in r3[1:] if r[0] == "ourwin"]
    L.append(r"\begin{table}[htbp]\centering")
    L.append(r"\caption{External 3-metric ratios x10\_RLB/trimTSO and x11\_RLB/trimTSO (RLB window) and internal "
             r"none/trimTSO ratios (our window). Verbatim from ext72 ratio3.tsv. "
             r"Exact13 ratio summary: HCM 10.0$\times$/4.5$\times$/7.5$\times$, RVA 2.0$\times$/1.9$\times$ "
             r"(direction preserved on all three metrics, 5/5 samples).}")
    L.append(r"\label{tab:extratio}")
    L.append(r"\small")
    L.append(r"\begin{tabular}{lllrrrrr}")
    L.append(r"\hline")
    L.append(r"Window & sample & metric & trimTSO & x10\_RLB & x10\_RLB/trimTSO & x11\_RLB & x11\_RLB/trimTSO \\")
    L.append(r"\hline")
    for r in ext:
        L.append(" & ".join(esc(c) for c in r) + r" \\")
    L.append(r"\hline")
    L.append(r"\multicolumn{8}{l}{\emph{internal ourwin (ext72 recompute, 2 runs) --- columns below: none / trimTSO / none-per-trimTSO}} \\")
    L.append(r"\hline")
    for r in inte:
        # r = [ourwin, sample, metric, none, trimTSO, none/trimTSO]
        L.append(r" & ".join(esc(c) for c in [r[0], r[1], r[2], r[3], r[4], r[5], "", ""]) + r" \\")
    L.append(r"\hline")
    L.append(r"\end{tabular}")
    L.append(r"\end{table}")

    # ---- (d) independence metadata ----
    i73 = read_tsv(IND73)
    i73h, i73 = i73[0], i73[1:]
    keep = ["sample", "SRR", "BioProject", "BioSample", "platform",
            "library_kit(design)", "collection_date", "isolate/strain", "runs_per_SRS_in_project"]
    L.append(r"\begin{table}[htbp]\centering")
    L.append(r"\caption{Independence metadata of the external libraries (5 independent libraries, "
             r"2 nested batches 3$+$2; zero same-library replicate runs). Verbatim from ext73 "
             r"independence73.tsv. CTRL libraries share a run batch with RVA but are a different kit "
             r"(NEBNext, TSO-free) and are not counted as independent samples.}")
    L.append(r"\label{tab:extindep}")
    L.append(r"\footnotesize")
    L.append(r"\begin{tabular}{llllllll}")
    L.append(r"\hline")
    L.append("Sample & SRR & BioProject & BioSample & platform & kit & collected & isolate/strain \\\\")
    L.append(r"\hline")
    ix = {k: i73h.index(k) for k in keep}
    for r in i73:
        cells = [r[ix["sample"]], r[ix["SRR"]], r[ix["BioProject"]].split("/")[0], r[ix["BioSample"]],
                 r[ix["platform"]], r[ix["library_kit(design)"]], r[ix["collection_date"]], r[ix["isolate/strain"]]]
        L.append(" & ".join(esc(c) for c in cells) + r" \\")
    L.append(r"\hline")
    L.append(r"\end{tabular}")
    L.append(r"\end{table}")

    # ---- (e) over-trim bounds + ONT mechanism notes ----
    L.append(r"\begin{table}[htbp]\centering")
    L.append(r"\caption{External over-trim bounds, read-length shift and the ONT $\approx$2$\times$ "
             r"mechanism (narrative table; verbatim from ext73/74).}")
    L.append(r"\label{tab:exttrim}")
    L.append(r"\small")
    L.append(r"\begin{tabular}{p{0.24\textwidth}p{0.70\textwidth}}")
    L.append(r"\hline")
    L.append(r"Item & Recorded value (source) \\")
    L.append(r"\hline")
    L.append(r"Read-length distribution & all 5 external libraries shift parallel by $-$1.4 to $-$9.8 bp "
             r"(ONT $-$10 bp), consistent with adapter-stub removal; no distribution collapse; the 2 CTRL "
             r"libraries are identical across none / trimTSO (RLB window) / x10\_RLB \hfill[overtrim S3/§0]\\")
    L.append(r"Mis-cut rate, TSO-free reads & CTRL: trimTSO (RLB window) 0.0019--0.0028\% (84--127 reads per 4.4--4.5M); "
             r"x10\_RLB 0.00004--0.00007\% $\Rightarrow$ essentially zero \hfill[overtrim S3.1]\\")
    L.append(r"True mis-cut upper bound & HCM31 0.044\% (trimTSO, RLB window); RVA100s 0.19\% (residual examples all "
             r"adapter-derived, $\leq$1mm/offset error fragments); 92.8--95.4\% of changed trace-free reads "
             r"are legitimate 10--12 bp RLB terminal fragments \hfill[overtrim S3.2]\\")
    L.append(r"ONT exact rate & no known true boundaries $\Rightarrow$ exact over-trim rate not directly "
             r"computable (stated as a limitation); indirect checks: parallel length shift, terminal-junction "
             r"retention, CTRL-level mis-firing \hfill[overtrim S3/onttrim]\\")
    L.append(r"ONT $\approx$2$\times$ mechanism & deposited ONT reads (SRR40853910/82) are already "
             r"basecaller adapter-trimmed (ligation adapters 0 at ends/internals); 5' end $=$ TSO tail 8 bp "
             r"(AACATGGG) + insert; 3' end $=$ 27 bp stub (TSOR[0:27], flush 15.9\%, $\approx$74\% with noise "
             r"tails). The class that separates trimTSO from x10 (short 10--12 bp / partial terminal fragments) is "
             r"absent from the deposited data (shortonly: HCM 1.25--1.80\% vs RVA 0.01--0.02\%); the 27 bp stub "
             r"is cut similarly by both arms (48.9\% $\to$ 0.14/0.27\%), so the ratio shrinks from "
             r"10--165$\times$ to 1.9--2.0$\times$ \hfill[onttrim conclusion 1]\\")
    L.append(r"Untrimmed ONT fastq & does not exist in SRA (submitted files are \emph{filtered}; pair runs "
             r"are Illumina NEBNext non-TSO; 2 additional SMART-9N$\times$ONT runs also pre-trimmed) "
             r"\hfill[onttrim conclusion 2]\\")
    L.append(r"\hline")
    L.append(r"\end{tabular}")
    L.append(r"\end{table}")

    os.makedirs(OUTDIR, exist_ok=True)
    out = os.path.join(OUTDIR, "tableS_external.tex")
    with open(out, "w") as f:
        f.write("\n".join(L) + "\n")
    print("wrote", out, "rows8arm=", len(rows))

if __name__ == "__main__":
    sys.exit(main() or 0)
