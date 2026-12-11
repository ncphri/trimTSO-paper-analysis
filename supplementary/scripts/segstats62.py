#!/usr/bin/env python3
# segstats62.py — ext62 ③: 型別セグメントの bwa(hg38) アラインメントから結合部ゲノム位置分布を統計
# 用法: python3 segstats62.py SEG.bam FASTA_DIR OUT_TSV EXAMPLES_TXT
import sys, collections, glob, os
import pysam
bam, fadir, outp, exout = sys.argv[1:5]
n_input = {}
for fa in glob.glob(f"{fadir}/seg62_*.fa"):
    typ = os.path.basename(fa)[len("seg62_"):-3]
    n = sum(1 for l in open(fa) if l.startswith(">"))
    n_input[typ] = n
stats = {}
examples = collections.defaultdict(list)
sf = pysam.AlignmentFile(bam, "rb")
for r in sf:
    if r.is_unmapped or r.is_secondary or r.is_supplementary: continue
    if r.mapping_quality < 30: continue
    typ, lib, mate, idx, orient, pool = r.query_name.split("|")
    if typ == "internal": continue
    if orient == "5p":
        jpos = r.reference_start if not r.is_reverse else r.reference_end
    else:
        jpos = r.reference_end if not r.is_reverse else r.reference_start
    ch = r.reference_name
    st = stats.setdefault(typ, {"bins": collections.Counter(), "chrs": collections.Counter(),
                                "perexact": collections.Counter(), "mapped": 0, "ex": []})
    st["mapped"] += 1
    st["bins"][(ch, jpos // 1000)] += 1
    st["chrs"][ch] += 1
    if len(st["ex"]) < 800 and r.mapping_quality >= 50 and r.query_length >= 60:
        st["ex"].append((r.query_name, r.reference_name, jpos, "-" if r.is_reverse else "+",
                         r.cigarstring, r.get_tag("NM"), r.query_length))
with open(outp, "w") as fo:
    fo.write("type\tn_input\tn_mapped\tmap_rate\tn_chr\tn_distinct_1kb_bins\ttop1_bin_frac\ttop10_bin_frac\ttop_bins\n")
    for typ in sorted(stats):
        st = stats[typ]
        m = st["mapped"]
        bins = st["bins"].most_common()
        top1 = bins[0][1] / m if bins else 0
        top10 = sum(c for _, c in bins[:10]) / m if bins else 0
        tb = ";".join(f"{c}:{b}kb={n}" for (c, b), n in bins[:5])
        fo.write(f"{typ}\t{n_input.get(typ,0)}\t{m}\t{m/n_input.get(typ,1):.4f}\t{len(st['chrs'])}\t{len(bins)}\t{top1:.4f}\t{top10:.4f}\t{tb}\n")
    for typ in sorted(set(n_input) - set(stats)):
        fo.write(f"{typ}\t{n_input[typ]}\t0\t0\t0\t0\t0\t0\t\n")
with open(exout, "w") as fe:
    for typ in sorted(stats):
        fe.write(f"## {typ} examples (junction hg38 pos, MAPQ>=50, seg>=60bp)\n")
        for e in stats[typ]["ex"][:6]:
            fe.write("\t".join(map(str, e)) + "\n")
print("SEGSTATS62_DONE")
