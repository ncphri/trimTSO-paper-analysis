#!/usr/bin/env python3
# lost58_extract.py — ext58: Set B 10 サンプルで入力/trimTSO/x10 を 1:1 順次突合し、
#   lost(trimTSO), lost(x10), 超過ペア（trimTSO で lost かつ x10 では非 lost）を抽出して詳細 TSV 化。
#   lost 定義 = run_eb1129.py verbatim 準拠：出力ペアのいずれか mate が長さ 0。
# 書き込み = work/ext58/out/ のみ。
import gzip, csv

W = "work/ext58"

def gopen(p): return gzip.open(p, "rt")
def name_of(h): return h[1:].split()[0] if h.startswith("@") else h.split()[0]

samples = []
for line in open(f"{W}/samples.tsv"):
    S = line.rstrip("\n").split("\t")[0]
    samples.append(S[:-5])  # 除 _L001

# 期待 lost 数（persample_setB_wide47.tsv の lost_pct × fp ペア数・ext20 記録）
PAIRS = {"S20260175-T_S1":183884,"S20260277-N_S1":222689,"S20260283-T_S7":153536,
         "S20260313-T_S37":136768,"S20260289-C_S13":62513,"NC_S96":8854,
         "S20260176-F_S2":864,"S20260307-N_S31":436282,"S20260308-N_S32":507229,
         "S20260321-N_S45":1824884}
WIDE = {}
with open(f"{W}/src/persample_setB_wide47.tsv") as f:
    for row in csv.DictReader(f, delimiter="\t"):
        if row["arm"] == "x10":
            WIDE[(row["sample"], row["arm"])] = float(row["lost_pct"])

out_c = open(f"{W}/out/lost58_counts.tsv", "w")
out_c.write("sample\tn_pairs\tname_mismatch\tlost_trimTSO\tlost_x10\texp_lost_x10\texcess\tlost_both\tlost_x10_only\n")
out_d = open(f"{W}/out/lost58_excess_detail.tsv", "w")
out_d.write("sample\tpair_idx\treadname\tzeroed_mates\tin_R1\tin_R2\tm_R1\tm_R2\tx10_R1\tx10_R2\n")
tot = dict(lost_trimTSO=0, lost_x10=0, excess=0, both=0, x10only=0, mism=0)
for SNB in samples:
    fin1 = gopen(f"{W}/fp_in/{SNB}_fp_R1.fastq.gz"); fin2 = gopen(f"{W}/fp_in/{SNB}_fp_R2.fastq.gz")
    fpm1 = gopen(f"{W}/out_real/{SNB}_trimTSO_R1.fastq.gz"); fpm2 = gopen(f"{W}/out_real/{SNB}_trimTSO_R2.fastq.gz")
    fx1 = gopen(f"{W}/out_real/{SNB}_x10_R1.fastq.gz"); fx2 = gopen(f"{W}/out_real/{SNB}_x10_R2.fastq.gz")
    n = lostm = lostx = excess = both = xonly = mism = 0
    while True:
        h1 = fin1.readline()
        if not h1: break
        s1 = fin1.readline().strip(); fin1.readline(); fin1.readline()
        h2 = fin2.readline(); s2 = fin2.readline().strip(); fin2.readline(); fin2.readline()
        hm1 = fpm1.readline(); ms1 = fpm1.readline().strip(); fpm1.readline(); fpm1.readline()
        hm2 = fpm2.readline(); ms2 = fpm2.readline().strip(); fpm2.readline(); fpm2.readline()
        hx1 = fx1.readline(); xs1 = fx1.readline().strip(); fx1.readline(); fx1.readline()
        hx2 = fx2.readline(); xs2 = fx2.readline().strip(); fx2.readline(); fx2.readline()
        if not (name_of(h1) == name_of(hm1) == name_of(hx1) == name_of(h2) == name_of(hm2) == name_of(hx2)):
            mism += 1
        lm = (len(ms1) == 0 or len(ms2) == 0)
        lx = (len(xs1) == 0 or len(xs2) == 0)
        n += 1
        if lm: lostm += 1
        if lx: lostx += 1
        if lm and lx: both += 1
        if lx and not lm: xonly += 1
        if lm and not lx:
            excess += 1
            z = "".join(c for c, i in (("1", len(ms1) == 0), ("2", len(ms2) == 0)) if i)
            out_d.write(f"{SNB}\t{n}\t{name_of(h1)}\t{z}\t{s1}\t{s2}\t{ms1}\t{ms2}\t{xs1}\t{xs2}\n")
    for f_ in (fin1, fin2, fpm1, fpm2, fx1, fx2): f_.close()
    expx = WIDE.get((SNB, "x10"), 0.0) * PAIRS[SNB] / 100.0
    out_c.write(f"{SNB}\t{n}\t{mism}\t{lostm}\t{lostx}\t{expx:.1f}\t{excess}\t{both}\t{xonly}\n")
    tot["lost_trimTSO"] += lostm; tot["lost_x10"] += lostx; tot["excess"] += excess
    tot["both"] += both; tot["x10only"] += xonly; tot["mism"] += mism
out_c.close(); out_d.close()
print("TOTALS", tot)
print("LOST58_EXTRACT_DONE")
