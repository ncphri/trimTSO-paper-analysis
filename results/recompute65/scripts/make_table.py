#!/usr/bin/env python3
"""ext65 stage3: aggregate per-library stage table + consistency checks.
Reads (on .32): ht2 filter stats, k2 euk stats, final filter stats, kraken reports.
Writes work/ext65/out/stage_table.tsv + stdout copy."""
import os, sys, gzip

O = "work/ext65"
D23="/home/ngsuser/Documents/230327Fastq"; D14="/home/ngsuser/Documents/261014Fastq"; D29="/home/ngsuser/Documents/261029Fastq"
def rawdir(s):
    if s.startswith("2022001"): return D23
    if s in ("NC_S96","S20260175-T_S1","S20260176-F_S2"): return D14
    return D29

LIBS = "20220010_S2 20220011_S3 20220012_S4 NC_S96 S20260175-T_S1 S20260176-F_S2 S20260277-N_S1 S20260283-T_S7 S20260289-C_S13 S20260299-U_S23 S20260307-N_S31 S20260308-N_S32 S20260313-T_S37 S20260318-T_S42 S20260320-T_S44 S20260321-N_S45".split()

def read_kv(p):
    d = {}
    if os.path.exists(p):
        for line in open(p):
            k, _, v = line.rstrip("\n").partition("\t")
            if k: d[k] = v
    return d

def count_raw_pairs(s):
    rd = rawdir(s)
    p = os.path.join(rd, s + "_L001_R1_001.fastq.gz")
    n = 0
    with gzip.open(p, "rt") as f:
        for i, line in enumerate(f):
            if i % 4 == 0:
                n += 1
    return n

def euk_rate_from_report(s):
    # root line (taxid 1) reads-classified + unassigned from report
    rep = os.path.join(O, "k2", s + ".report.txt")
    root = unassigned = None
    if os.path.exists(rep):
        for line in open(rep):
            f = line.rstrip("\n").split("\t")
            if len(f) >= 5:
                if f[3] == "U": unassigned = int(f[1])
                elif f[4].strip() == "root" or f[3] == "R": root = int(f[1])
    return root, unassigned

hdr = ["library","raw_pairs","human_removed_pairs","ht2_kept_pairs","ht2_align_rate",
       "k2_pairs","mate1_euk","mate2_euk","euk_removed_pairs","final_kept_pairs",
       "check_raw","check_ht2","check_final"]
rows = []
for s in LIBS:
    fs1 = read_kv(f"{O}/ht2/{s}.filter_stats.tsv")
    k2 = read_kv(f"{O}/k2/{s}.euk_stats.tsv")
    fs2 = read_kv(f"{O}/final/{s}.filter_stats.tsv")
    raw = int(fs1["total"]) if fs1 else None
    hrem = int(fs1["removed"]) if fs1 else None
    hkept = int(fs1["kept"]) if fs1 else None
    # alignment rate from hisat2 log
    rate = "?"
    lg = f"{O}/logs/ht2_{s}.log"
    if os.path.exists(lg):
        for line in open(lg):
            if "overall alignment rate" in line:
                rate = line.split()[0]
    kp = int(k2["pairs"]) if k2 else None
    m1 = int(k2["mate1_euk"]) if k2 else None
    m2 = int(k2["mate2_euk"]) if k2 else None
    erem = int(k2["pair_euk_removed"]) if k2 else None
    fkept = int(fs2["kept"]) if fs2 else None
    frem = int(fs2["removed"]) if fs2 else None
    c1 = "OK" if (raw is not None and hrem is not None and hkept is not None and raw == hrem + hkept) else "FAIL"
    c2 = "OK" if (hkept is not None and kp == hkept) else "FAIL"
    c3 = "OK" if (hkept == (frem + fkept if fs2 else None) and erem == frem) else "FAIL"
    rows.append([s, raw, hrem, hkept, rate, kp, m1, m2, erem, fkept, c1, c2, c3])

with open(f"{O}/out/stage_table.tsv", "w") as f:
    f.write("\t".join(hdr) + "\n")
    for r in rows:
        f.write("\t".join(str(x) for x in r) + "\n")
print("\t".join(hdr))
for r in rows:
    print("\t".join(str(x) for x in r))
