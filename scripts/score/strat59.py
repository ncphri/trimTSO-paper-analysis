#!/usr/bin/env python3
# strat59.py — 層別版: res13（13mer exact 含有）別に分けて、①末端 k4〜k8 一致率・②緩い誤差（13bp≤2mm 両端）率を測定
#   res13-negative 層 ＝ 「TSO を含まないリード」の組成分布一致偶然基準（同一ライブラリー内）
# 使い方: strat59.py <label> <out_tsv> R1=path [R2=path]
import gzip, sys, os, collections
from multiprocessing import Pool
TSOF = "AAGCAGTGGTATCAACGCAGAGTACATGGG"
def rc(s): return s[::-1].translate(str.maketrans("ACGT", "TGCA"))
TSOR = rc(TSOF)
ADAPS = (TSOF, TSOR)
KS = {k: {A[i:i+k].encode() for A in ADAPS for i in range(len(A)-k+1)} for k in (4,5,6,7,8)}
W13 = [A[i:i+13].encode() for A in ADAPS for i in range(18)]
WLEN = 13; MAXMM = 2; EDGE = 3; REGION = 50; WIN = 54
SEEDS = collections.defaultdict(list)
ADAPB = (TSOF.encode(), TSOR.encode())
for ai, A in enumerate(ADAPB):
    for a0 in range(len(A) - WLEN + 1):
        for d in (0, 4, 8):
            SEEDS[A[a0+d:a0+d+4]].append((ai, a0, d))
SEEDS = dict(SEEDS)

def loose_hit(s):
    L = len(s)
    if L < WLEN: return None
    ends = [(0, min(WIN, L))] if L <= 2*REGION else [(0, min(WIN, L)), (max(0, L-WIN), L)]
    best = None
    for (g0, g1) in ends:
        w = s[g0:g1]
        for i in range(len(w) - 3):
            cand = SEEDS.get(w[i:i+4])
            if not cand: continue
            for (ai, a0, d) in cand:
                A = ADAPB[ai]
                p = g0 + i - d
                if p < 0 or p + WLEN > L: continue
                if p > REGION and p + WLEN < L - REGION: continue
                mm = sum(1 for t in range(WLEN) if s[p+t] != A[a0+t])
                if mm > MAXMM: continue
                e = WLEN; mml = mm
                while a0 + e < len(A) and p + e < L:
                    nm = mml + (0 if s[p+e] == A[a0+e] else 1)
                    if nm > MAXMM: break
                    mml = nm; e += 1
                u = 0; mmu = mm
                while a0 - u - 1 >= 0 and p - u - 1 >= 0:
                    nm = mmu + (0 if s[p-u-1] == A[a0-u-1] else 1)
                    if nm > MAXMM: break
                    mmu = nm; u += 1
                ml = e + u; plo = p - u
                if best is None or ml > best[0]: best = (ml, plo)
    return best

def chunk_worker(args):
    path, idx, nchunk = args
    # strata: 0=res13-neg, 1=res13-pos; each: [n, k4..k8 (5), loose, looseF5, looseF3]
    st = [[0]*9, [0]*9]
    with gzip.open(path, "rb") as f:
        j = -1
        while True:
            h = f.readline()
            if not h: break
            s = f.readline().strip(); f.readline(); f.readline()
            j += 1
            if j % nchunk != idx: continue
            L = len(s)
            res = any(w in s for w in W13)
            z = st[1 if res else 0]
            z[0] += 1
            for ki, k in enumerate((4,5,6,7,8)):
                if L >= k and (s[:k] in KS[k] or s[-k:] in KS[k]): z[1+ki] += 1
            if res: continue
            b = loose_hit(s)
            if b:
                ml, plo = b
                z[6] += 1
                if plo <= EDGE: z[7] += 1
                if plo + ml >= L - EDGE: z[8] += 1
    return st

def main():
    label, outp = sys.argv[1], sys.argv[2]
    mates = []
    for a in sys.argv[3:]:
        m, pth = a.split("=", 1); mates.append((m, pth))
    nproc = 14
    for mate, path in mates:
        jobs = [(path, i, nproc) for i in range(nproc)]
        tot = [[0]*9, [0]*9]
        with Pool(nproc) as pool:
            for st in pool.imap_unordered(chunk_worker, jobs):
                for z in (0,1):
                    for c in range(9): tot[z][c] += st[z][c]
        for z, name in ((0,"res13neg"),(1,"res13pos")):
            n = tot[z][0]
            row = [label, mate, name, n] + tot[z][1:6] + [tot[z][6], tot[z][7], tot[z][8]]
            with open(outp, "a") as fo:
                fo.write("\t".join(map(str, row)) + "\n")
    print("STRAT_DONE", label, flush=True)

if __name__ == "__main__":
    main()
