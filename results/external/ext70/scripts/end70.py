#!/usr/bin/env python3
# end70.py — ext70 末端実測: raw fastq の 5'/3' 端の候補アダプタ一致長分布＋内部 13bp 出現
# 用法: end70.py <in.fastq[.gz]> <label> > tsv
# 出力: candidate \t n \t n5_13 \t n3_13 \t n_any13 \t hist5(最長一致長 k=0..len の count; ':' 区切り) \t hist3
import gzip, sys

def rc(s): return s[::-1].translate(str.maketrans("ACGT", "TGCA"))

CANDS = {
    "ourTSOF":   "AAGCAGTGGTATCAACGCAGAGTACATGGG",
    "ourTSOR":   rc("AAGCAGTGGTATCAACGCAGAGTACATGGG"),
    "ourP25":    "AAGCAGTGGTATCAACGCAGAGTAC",
    "paperSSP":  "GCTAATCATTGCAAGCAGTGGTATCAACGCAGAGTACATGGG",
    "paperSSPrc": rc("GCTAATCATTGCAAGCAGTGGTATCAACGCAGAGTACATGGG"),
    "paperRLBtso":  "GCTAATCATTGCTTTTTCGTGCGCCGCTTCAACATGGG",
    "paperRLBtsorc": rc("GCTAATCATTGCTTTTTCGTGCGCCGCTTCAACATGGG"),
    "paperRLBrt": "TTTTTCGTGCGCCGCTTCAAC",
    "paperRLBpcr": "TTTTTCGTGCGCCGCTTCA",
    "anchorGCAATGATTAGC": "GCAATGATTAGC",
}

def lcp(h, c):
    k = 0
    m = min(len(h), len(c))
    while k < m and h[k] == c[k]:
        k += 1
    return k

def lcs(h, c):  # suffix match length (read tail vs adapter tail)
    k = 0
    m = min(len(h), len(c))
    while k < m and h[len(h)-1-k] == c[len(c)-1-k]:
        k += 1
    return k

path, label = sys.argv[1], sys.argv[2]
op = gzip.open if path.endswith(".gz") else open
n = 0
h5 = {c: {} for c in CANDS}
h3 = {c: {} for c in CANDS}
n5 = {c: 0 for c in CANDS}
n3 = {c: 0 for c in CANDS}
nany = {c: 0 for c in CANDS}
with op(path, "rt") as f:
    while True:
        hline = f.readline()
        if not hline: break
        s = f.readline().strip(); f.readline(); f.readline()
        n += 1
        head = s[:42]; tail = s[-42:] if len(s) >= 42 else s
        for c, seq in CANDS.items():
            k = lcp(head, seq)
            h5[c][k] = h5[c].get(k, 0) + 1
            if k >= 13: n5[c] += 1
            k3 = lcs(tail, seq)
            h3[c][k3] = h3[c].get(k3, 0) + 1
            if k3 >= 13: n3[c] += 1
            if seq[:13] in s or seq[-13:] in s: nany[c] += 1
print(f"# label={label} file={path} n={n}")
for c, seq in CANDS.items():
    hist5 = ":".join(str(h5[c].get(k, 0)) for k in range(len(seq) + 1))
    hist3 = ":".join(str(h3[c].get(k, 0)) for k in range(len(seq) + 1))
    print(f"{c}\t{seq}\t{n5[c]}\t{n3[c]}\t{nany[c]}\t{hist5}\t{hist3}", flush=True)
