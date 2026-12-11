#!/usr/bin/env python3
# gen60.py — ext60: 結合部型付き合成プール poolJ 生成（正解付き）
# 用法: gen33.py <POOL名> <N_PER> <seed>
# 型（ext24 posclass24 定義準拠・BRIEF ext33）:
#  A_p5_prediv : TSOF[:k] + ins        (k=13..25)  5'側 前方断片分歧（p5_prediv）
#  B_p5_suf    : TSOF[a0:25] + ins     (a0=1..13)  5'側 後方断片（p5_suf・実測最頻 a0=1/2/3）
#  C_suf_p3    : ins + TSOR[a0:30]     (a0=1..24)  3'側 後方断片 flush（p3_suf＝x10 残り 5,630 本の型）
#  C_pre_p3    : ins + P25R[:j]        (j=1..24)   3'側 P25R 先頭一致・末尾欠損（BRIEF 文字どおり P25R[:j]）
#  D5_full/D5_P25/D3_full/D3_P25R      対照＝完全一致アダプタ（TSOF30/P25/TSOR30/P25R）
# 入れ物・源・分布 = ext19 と同一（ゲノム 10 種重み付き・実測挿入長分布 real_insert_hist ALL）
# R2 = rc(R1)（gen19 と同一の簡略化）・品質 F(Q37) 一定
import gzip, random, os, sys, bisect
G = "work/ext60/data/genomes"
OUT = "work/ext60"
HIST = "work/ext60/data/real_insert_hist.tsv"
GENOMES = [
    ("2697049", "SARS-CoV-2", 15), ("208893", "RSV-A", 13), ("147711", "RhinovirusA", 12),
    ("10376", "EBV", 12), ("687340", "TTV", 10), ("333760", "HPV16", 8),
    ("9606", "human_chr1", 15), ("28037", "Smitis", 6), ("29466", "Vparvula", 5),
    ("165179", "Pcopri", 4),
]
VIRUS_TAX = {"2697049", "208893", "147711", "10376", "687340", "333760"}
seqs = {}
for tax, tag, w in GENOMES:
    s = ""
    for ln in open(f"{G}/{tax}_{tag}.fa"):
        if not ln.startswith(">"):
            s += ln.strip()
    assert len(s) > 3000, (tax, len(s))
    seqs[tax] = s
lens = []; wts = []
for ln in open(HIST):
    if ln.startswith("scope"):
        continue
    sc, L, n = ln.rstrip("\n").split("\t")
    if sc == "ALL":
        lens.append(int(L)); wts.append(int(n))
tot = sum(wts); cum = []; acc = 0
for w in wts:
    acc += w; cum.append(acc)
assert acc == tot
def sample_ins(rng):
    return lens[bisect.bisect(cum, rng.random() * tot)]
def rc(s):
    return s.translate(str.maketrans("ACGT", "TGCA"))[::-1]
TSOF = "AAGCAGTGGTATCAACGCAGAGTACATGGG"
TSOR = rc(TSOF)
P25 = TSOF[:25]
P25R = TSOR[5:30]
assert P25 == "AAGCAGTGGTATCAACGCAGAGTAC" and P25R == "GTACTCTGCGTTGATACCACTGCTT"
POOL = sys.argv[1] if len(sys.argv) > 1 else "poolJ"
N_PER = int(sys.argv[2]) if len(sys.argv) > 2 else 2000
seed = int(sys.argv[3]) if len(sys.argv) > 3 else 3301
SPEC = []
for k in range(13, 26):
    SPEC.append(("A_p5_prediv", "k", k, lambda ins, k=k: TSOF[:k] + ins))
for a0 in range(1, 14):
    SPEC.append(("B_p5_suf", "a0", a0, lambda ins, a0=a0: TSOF[a0:25] + ins))
for a0 in range(1, 25):
    SPEC.append(("C_suf_p3", "a0", a0, lambda ins, a0=a0: ins + TSOR[a0:30]))
for j in range(1, 25):
    SPEC.append(("C_pre_p3", "j", j, lambda ins, j=j: ins + P25R[:j]))
SPEC.append(("D5_full", "none", 30, lambda ins: TSOF + ins))
SPEC.append(("D5_P25", "none", 25, lambda ins: P25 + ins))
SPEC.append(("D3_full", "none", 30, lambda ins: ins + TSOR))
SPEC.append(("D3_P25R", "none", 25, lambda ins: ins + P25R))
taxes = [t for t, _, _ in GENOMES]; weights = [w for _, _, w in GENOMES]
rng = random.Random(seed)
d = f"{OUT}/{POOL}"
os.makedirs(d, exist_ok=True)
f1 = gzip.open(f"{d}/SYN_{POOL}_R1.fastq.gz", "wt")
f2 = gzip.open(f"{d}/SYN_{POOL}_R2.fastq.gz", "wt")
truth = open(f"{d}/truth_{POOL}.tsv", "w")
truth.write("readid\ttype\tpname\tparam\ttruth_taxid\tis_virus\tinsert_len\tinsert_seq\n")
i = 0
for typ, pname, par, fn in SPEC:
    for _ in range(N_PER):
        i += 1
        rid = f"{POOL}_{i:06d}"
        tax = rng.choices(taxes, weights=weights)[0]
        g = seqs[tax]
        il = sample_ins(rng)
        p = rng.randint(0, len(g) - max(il, 1) - 1)
        ins0 = g[p:p + il] if il > 0 else ""
        r1 = fn(ins0)
        r2 = rc(r1)
        f1.write(f"@{rid}\n{r1}\n+\n{'F' * len(r1)}\n")
        f2.write(f"@{rid}\n{r2}\n+\n{'F' * len(r2)}\n")
        truth.write(f"{rid}\t{typ}\t{pname}\t{par}\t{tax}\t{1 if tax in VIRUS_TAX else 0}\t{il}\t{ins0}\n")
f1.close(); f2.close(); truth.close()
print(f"GENJ_OK pool={POOL} pairs={i} specs={len(SPEC)} n_per={N_PER} seed={seed}")
