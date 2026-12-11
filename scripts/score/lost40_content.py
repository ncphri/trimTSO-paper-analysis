#!/usr/bin/env python3
# lost40_content.py — ext40: Set B 消失ペア（いずれか mate が trim 後 0bp）の x11 全件同定＋入力側 motif 構造分類
# ext36 lost36_content.py verbatim 流用・arm を x11 のみに変更（arm_paths のみ変更）
# 入力 = fp（既存7=/tmp/tsoreal2/in・新規3=work/ext20/in）＋ x11 出力 = work/ext38/out/setB_*
# 分類ロジック = work/ext14/scripts/lost14.py と同一（承認済みレシピ verbatim）
# 書き込み = work/ext40 のみ。使い方: python3 lost40_content.py [SAMPLE_SHORT ...]（省略=全10件）
import gzip, sys, os

TSOF  = "AAGCAGTGGTATCAACGCAGAGTACATGGG"          # TSO_FWD30
TSOR  = "CCCATGTACTCTGCGTTGATACCACTGCTT"          # TSO_RC30 = rc(TSOF)
PRF   = "AAGCAGTGGTATCAACGCAGAGTAC"               # PRIMER_FWD25 = TSOF[:25]
PRR   = "GTACTCTGCGTTGATACCACTGCTT"               # PRIMER_RC25 = TSOR[:25]
def rc(s): return s.translate(str.maketrans("ACGT", "TGCA"))[::-1]
assert rc(TSOF) == TSOR and rc(PRF) == PRR
WIN13 = [TSOF[i:i+13] for i in range(21)] + [TSOR[i:i+13] for i in range(21)]
WIN20 = [TSOF[i:i+20] for i in range(11)] + [TSOR[i:i+20] for i in range(11)]
MOTIFS = {"TSOF30": TSOF, "TSOR30": TSOR, "PRIMER25": PRF, "PRIMER_RC25": PRR}
ADAPTERS = [TSOF, TSOR, PRF, PRR]

def occ(seq, pat):
    pos = []; i = seq.find(pat)
    while i >= 0:
        pos.append(i); i = seq.find(pat, i+1)
    return pos

def read_profile(s):
    L = len(s)
    p = {"len": L, "n13": sum(s.count(w) for w in WIN13),
         "n20": sum(s.count(w) for w in WIN20),
         "hits": {nm: occ(s, pat) for nm, pat in MOTIFS.items() if occ(s, pat)}}
    cov = [False]*L
    def mark(a, b):
        for i in range(max(0, a), min(L, b)): cov[i] = True
    for pat in MOTIFS.values():
        for q in occ(s, pat): mark(q, q+len(pat))
    for w in WIN20:
        for q in occ(s, w): mark(q, q+len(w))
    for A in ADAPTERS:
        for k in range(min(12, L), 7, -1):
            if s[:k] == A[-k:]: mark(0, k)
            if s[-k:] == A[:k]: mark(L-k, L)
    p["covfrac"] = (sum(cov)/L) if L else 1.0
    return p

def pair_class(jseq, p1, p2, z1, z2):
    j13 = p1["n13"] + p2["n13"]
    has30 = any(("TSOF30" in p["hits"] or "TSOR30" in p["hits"]) for p in (p1, p2))
    has_primer = any(("PRIMER25" in p["hits"] or "PRIMER_RC25" in p["hits"]) for p in (p1, p2))
    dimer = (TSOR + TSOF) in jseq or (TSOF + TSOR) in jseq
    nz = [p for p, z in ((p1, z1), (p2, z2)) if not z]
    all_cov = min((p["covfrac"] for p in nz), default=1.0)
    adapter_only = all_cov >= 0.90
    partial = 0.30 <= all_cov < 0.90
    if dimer and adapter_only:  return "01_TSOダイマー(30+30連結・アダプタのみ)"
    if j13 >= 2 and adapter_only: return "02_TSO連結/多重(13mer>=2・アダプタのみ)"
    if adapter_only and has30:    return "03_TSO含有アダプタのみ(13mer<=1)"
    if adapter_only and has_primer: return "10_primerダイマー(PRICER25系統のみ)"
    if adapter_only:              return "04_アダプタのみ(TSO窓なし)"
    if j13 == 0 and not has_primer: return "20_実領域リード(TSO/primer motif無し)"
    if partial:                   return "30_部分アダプタ+実挿入(junction混在)"
    return "40_その他(実挿主体・TSO窓あり)"

def iter_fq(path):
    with gzip.open(path, "rt") as f:
        while True:
            h = f.readline()
            if not h: return
            s = f.readline().rstrip("\n"); f.readline(); f.readline()
            yield h[1:].split()[0], s

# (short, full, in_dir, nb38)
SAMPLES = [
  ("S20260175-T_S1","S20260175-T_S1_L001","/tmp/tsoreal2/in","S20260175-T_S1"),
  ("S20260277-N_S1","S20260277-N_S1_L001","/tmp/tsoreal2/in","S20260277-N_S1"),
  ("S20260283-T_S7","S20260283-T_S7_L001","/tmp/tsoreal2/in","S20260283-T_S7"),
  ("S20260313-T_S37","S20260313-T_S37_L001","/tmp/tsoreal2/in","S20260313-T_S37"),
  ("S20260289-C_S13","S20260289-C_S13_L001","/tmp/tsoreal2/in","S20260289-C_S13"),
  ("NC_S96","NC_S96_L001","/tmp/tsoreal2/in","NC_S96"),
  ("S20260176-F_S2","S20260176-F_S2_L001","/tmp/tsoreal2/in","S20260176-F_S2"),
  ("S20260307-N_S31","S20260307-N_S31_L001","work/ext20/in","S20260307-N_S31_L001"),
  ("S20260308-N_S32","S20260308-N_S32_L001","work/ext20/in","S20260308-N_S32_L001"),
  ("S20260321-N_S45","S20260321-N_S45_L001","work/ext20/in","S20260321-N_S45_L001"),
]
W = "work/ext40"
X11OUT = "work/ext38/out"

def arm_paths(short, full, indir, nb38):
    return {
      "x11": (f"{X11OUT}/setB_{nb38}_x11_R1.fastq.gz",  f"{X11OUT}/setB_{nb38}_x11_R2.fastq.gz"),
    }

want = set(sys.argv[1:])
detF = open(f"{W}/out/lost40_detail_setB.tsv", "a")
detF.write("sample\tarm\trid\twhich\tin_len1\tin_len2\tarm_len1\tarm_len2\tn13_1\tn13_2\tcov1\tcov2\tclass\n")
sumF = open(f"{W}/out/lost40_class_summary.tsv", "a")
sumF.write("sample\tarm\tpairs\tname_mismatch\tlost\tR1zero\tR2zero\tboth\tclass_counts\n")

for (short, full, indir, nb38) in SAMPLES:
    if want and short not in want: continue
    IN1 = f"{indir}/{full}_fp_R1.fastq.gz"; IN2 = f"{indir}/{full}_fp_R2.fastq.gz"
    arms = arm_paths(short, full, indir, nb38)
    itI1, itI2 = iter_fq(IN1), iter_fq(IN2)
    its = {a: (iter_fq(p1), iter_fq(p2)) for a, (p1, p2) in arms.items()}
    n = 0; nmis = {a: 0 for a in arms}
    stat = {a: {"lost":0,"R1zero":0,"R2zero":0,"both":0,"cnt":{}} for a in arms}
    while True:
        try:
            h1i, s1i = next(itI1); h2i, s2i = next(itI2)
        except StopIteration:
            break
        n += 1
        aseq = {}
        for a in arms:
            try:
                h1a, s1a = next(its[a][0]); h2a, s2a = next(its[a][1])
            except StopIteration:
                print(f"STREAM_EXHAUSTED {short} {a} at pair {n}", file=sys.stderr); sys.exit(2)
            if h1a != h1i or h2a != h2i:
                nmis[a] += 1
                if nmis[a] <= 3:
                    print(f"# NAME_MISMATCH {short} {a} #{n}: arm={h1a}/{h2a} in={h1i}/{h2i}", file=sys.stderr)
                continue
            aseq[a] = (s1a, s2a)
        hit = [a for a in arms if a in aseq and (len(aseq[a][0]) == 0 or len(aseq[a][1]) == 0)]
        if not hit: continue
        p1 = read_profile(s1i); p2 = read_profile(s2i)
        for a in hit:
            s1a, s2a = aseq[a]
            z1, z2 = len(s1a) == 0, len(s2a) == 0
            cls = pair_class(s1i + s2i, p1, p2, z1, z2)
            w = "both" if (z1 and z2) else ("R1zero" if z1 else "R2zero")
            st = stat[a]; st["lost"] += 1; st[w] += 1
            st["cnt"][cls] = st["cnt"].get(cls, 0) + 1
            detF.write(f"{short}\t{a}\t{h1i}\t{w}\t{len(s1i)}\t{len(s2i)}\t{len(s1a)}\t{len(s2a)}\t"
                       f"{p1['n13']}\t{p2['n13']}\t{p1['covfrac']:.2f}\t{p2['covfrac']:.2f}\t{cls}\n")
    for a in arms:
        st = stat[a]
        sumF.write(f"{short}\t{a}\t{n}\t{nmis[a]}\t{st['lost']}\t{st['R1zero']}\t{st['R2zero']}\t{st['both']}\t" +
                   ";".join(f"{k}={v}" for k, v in sorted(st["cnt"].items())) + "\n")
    detF.flush(); sumF.flush()
    print(f"SAMPLE_DONE {short} pairs={n} " + " ".join(f"{a}:lost={stat[a]['lost']}/nmis={nmis[a]}" for a in arms), flush=True)
detF.close(); sumF.close()
print("LOST40_CONTENT_DONE")
