#!/usr/bin/env python3
# 補足表 tableS_negstruct.tex = 陰性対照＋構造 1 表
# 転記元（verbatim・創作禁止）:
#   - internal evaluation record (2026-12-08) §1（陰性対照）・§2（シャッフル偶然一致）・
#     §3（座位分布）・§4（primer25 境界・代表例）・§5（判定）
#   - internal evaluation record (2026-12-09) §2（S13_R1 注記文案＝ext64 確定文案）
# 出力 = output/tableS_negstruct.tex
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
OUTDIR = os.environ.get("OUTDIR", os.path.join(HERE, "output"))

def main():
    L = []
    L.append(r"% 補足 = 陰性対照＋構造 1 表（生成: figures/tableS_negstruct_gen.py）")
    L.append(r"% 転記元 = internal evaluation record (2026-12-08) S1/S2/S3/S4/S5（ext62・全数値 verbatim）")
    L.append(r"%        + internal evaluation record (2026-12-09) S2（S13_R1 注記文案＝ext64 確定）")
    L.append(r"\begin{table}[htbp]")
    L.append(r"\centering")
    L.append(r"\caption{Negative controls, chance-match rate, locus distribution and the "
             r"SMART-9N structural signature of the claimed junction types (ext62).}")
    L.append(r"\label{tab:negstruct}")
    L.append(r"\small")
    L.append(r"\textbf{(a) Negative controls}（same classifier, none arm; per-million rates）:\\[2pt]")
    L.append(r"\begin{tabular}{lrrrr}")
    L.append(r"\hline")
    L.append(r"Control group & reads & Type A (p5\_prediv) & C\_suf & notes \\")
    L.append(r"\hline")
    L.append(r"20220010/11/12, raw arm (no preprocessing) & 6,551,396 & \textbf{0} & \textbf{1} (0.15/M) & C\_sufdiv 3, all others 0 \\")
    L.append(r"20220010/11/12, fastp arm & 6,578 & 0 & 0 & all types 0 \\")
    L.append(r"2023 run, 12 others + Undetected (S13 excluded) & 29,507,262 & \textbf{0} & \textbf{0} & B 1, C\_pre 2, C\_sufdiv 22 ($\leq$0.8/M) \\")
    L.append(r"Real data (REAL12 fp, none arm) & 9,166,254 & 1,559,200 (170,102/M $=$ 17.0\%) & 569,225 (6.2\%) & reference \\")
    L.append(r"\hline")
    L.append(r"\end{tabular}")
    L.append(r"\par\medskip")
    L.append(r"\textbf{(b) Chance-match rate}（same classifier on shuffled reads; REAL12 fp, "
             r"within-read base shuffle, seed 62, 9,159,676 reads）:\\[2pt]")
    L.append(r"\begin{tabular}{lr}")
    L.append(r"\hline")
    L.append(r"Type A & 1 read (0.11/M) $=$ real-data rate $\times \approx 1/1{,}500{,}000$ \\")
    L.append(r"Type C\_suf & 1 read $\approx$ real-data rate $\times\ 1/560{,}000$ \\")
    L.append(r"B / C\_sufdiv / D3\_full / D5\_full & 7 / 8 / 0 / 0 \\")
    L.append(r"TSO-free raw arm & Type A 0/6.55M; 95\% upper bound 0.46/M (rule of three) $\geq 3.7\times10^{5}$ lower than real data \\")
    L.append(r"\hline")
    L.append(r"\end{tabular}")
    L.append(r"\par\medskip")
    L.append(r"\textbf{(c) Locus distribution}（bwa mem hg38, MAPQ $\geq$ 30 primary; 7 types $\times$ 20{,}000 segments, deterministic stride）:\\[2pt]")
    L.append(r"\begin{tabular}{lrrrrr}")
    L.append(r"\hline")
    L.append(r"Type & mapped (\%) & chr. & 1kb bins & top1 bin & top10 bins \\")
    L.append(r"\hline")
    L.append(r"Type A & 7,468 (37.3) & 26 & 2,020 & 7.0\% & 23.3\% \\")
    L.append(r"C\_suf & 8,658 (44.3) & 26 & 2,510 & 8.4\% & 24.8\% \\")
    L.append(r"all 7 types & --- & --- & --- & top1 4.5--8.4\% & --- \\")
    L.append(r"excluding chrM & Type A top1 $=$ 1.03\% & C\_suf top1 $=$ 0.69\% & 25 chr. & $>$2,000 bins & --- \\")
    L.append(r"control: 4177-type artifact & 189/190 at a single locus & (top1 $\approx$ 100\%) & --- & --- & --- \\")
    L.append(r"\hline")
    L.append(r"\end{tabular}")
    L.append(r"\par\medskip")
    L.append(r"\textbf{(d) Structural signature}（primer25 boundary）： Type A 1,559,200 reads, "
             r"100\% start at TSOF[0] (a0$=$0); \textbf{66.7\% (1,039,577) branch exactly at 25 bp} "
             r"$=$ primer25 (AAGCAGTGGTATCAACGCAGAGTAC, the SMART-9N PCR primer); mean 199 bp of genome "
             r"after the branch (99.75\% $\geq$ 30 bp). C\_suf 569,225 reads: \textbf{63.3\% (360,087) end "
             r"exactly at 25 bp} $=$ rc(primer25) $=$ TSOR[5:30] (GTACTCTGCGTTGATACCACTGCTT); strand "
             r"9,024/9,025 on the rc(primer25) side; mean 158 bp of genome before it (99.47\% $\geq$ 30 bp). "
             r"Representative read \texttt{AAGCAGTGGTATCAACGCAGAGTAC$|$CCCTCCC\dots} $=$ primer25 + "
             r"non-templated C + genome, the textbook SMART-9N template-switch structure; bwa-mapped "
             r"examples MAPQ $\geq$ 50, NM $\leq$ 2.\par")
    L.append(r"\footnotesize \textbf{S13\_R1 note (frozen wording, ext64)}: only 84.5\% "
             r"(1,025,753/1,213,964 reads) of S13\_R1 were analysable due to file corruption; even "
             r"assuming the missing 0.59\% are all target-type, the Type-A rate stays $\leq 1/29$ of "
             r"the real-data rate, leaving the conclusion unaffected. Honest records: the negative "
             r"controls are 2023 MiSeq while the real data are 2026 PaFuM (different sequencer); "
             r"the top bin of every type is chrM ${\sim}$11 kb (mitochondrial cDNA enrichment); "
             r"mapping rate 37--51\% (the rest is non-human, clinical metagenome).\end{table}")
    os.makedirs(OUTDIR, exist_ok=True)
    out = os.path.join(OUTDIR, "tableS_negstruct.tex")
    with open(out, "w") as f:
        f.write("\n".join(L) + "\n")
    print("wrote", out)

if __name__ == "__main__":
    sys.exit(main() or 0)
