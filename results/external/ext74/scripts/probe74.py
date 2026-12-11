#!/usr/bin/env python3
# probe74.py — 末端一致リードの構造分解: リード先頭がアダプタのどのオフセットから何 bp 一致し、
# その後に何が続くか（サンプリング表示＋集計）
# 用法: probe74.py <fastq[.gz]> <n_sample>
import gzip, sys, random
path, nmax = sys.argv[1], int(sys.argv[2])
TSOF = "GCTAATCATTGCTTTTTCGTGCGCCGCTTCAACATGGG"
def rc(s): return s.translate(str.maketrans("ACGT", "TGCA"))[::-1]
TSOR = rc(TSOF)
WINS = []
for A in (TSOF, TSOR):
    for j in range(len(A) - 12):
        WINS.append((A[j:j+13], A, j))
op = gzip.open if path.endswith(".gz") else open
random.seed(74)
hits = []
n = 0
with op(path, "rt") as fh:
    while True:
        h = fh.readline()
        if not h: break
        s = fh.readline().strip(); fh.readline(); fh.readline()
        L = len(s); n += 1
        if L < 13: continue
        found = None
        for w, A, j0 in WINS:
            p = s.find(w)
            while p != -1:
                j = j0; k = 13; li = p
                while j > 0 and li > 0 and s[li-1] == A[j-1]:
                    li -= 1; j -= 1; k += 1
                rj = j + k
                while rj < len(A) and li+k < L and s[li+k] == A[rj]:
                    rj += 1; k += 1
                if li == 0 or li + k >= L:
                    if found is None or k > found[2]:
                        found = (li, j, k, "F" if A is TSOF else "R")
                p = s.find(w, p+1)
        if found:
            hits.append((s, L, found))
print("# %s n=%d term_reads=%d" % (path, n, len(hits)))
# 集計: 5'接(li==0) vs 3'接(li+k==L)、j（アダプタ内オフセット）分布、k 分布
from collections import Counter
c5 = Counter(); c3 = Counter(); j5 = Counter(); j3 = Counter()
for s, L, (li, j, k, ori) in hits:
    if li == 0: c5[("5p", k >= 14)] += 1; j5[(ori, j)] += 1
    if li + k >= L: c3[("3p", k >= 14)] += 1; j3[(ori, j)] += 1
print("5p-touch:", dict(c5), " 3p-touch:", dict(c3))
print("5p top (ori,j):", j5.most_common(8))
print("3p top (ori,j):", j3.most_common(8))
for s, L, f in random.sample(hits, min(nmax, len(hits)))[:12]:
    li, j, k, ori = f
    A = TSOF if ori == "F" else TSOR
    print("--- L=%d %s j=%d k=%d li=%d" % (L, ori, j, k, li))
    if li == 0:
        print("read50:", s[:min(60, L)], "| expect A[%d:]=%s" % (j, A[j:j+40]))
    if li + k >= L:
        print("read30:", s[-30:], "| A[..%d]=%s" % (j+k, A[max(0,j+k-30):j+k]))
