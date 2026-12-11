#!/usr/bin/env python3
# loose59.py — ext59 独立基準②: primer25/TSO の任意部分への trimTSO より緩い誤差（13bp 窓・許容 2 ミスマッチ）
#   の局所アライメントをリード両端（先頭/末尾 54bp 窓、整列はリード端 ±50bp 内）にスキャン。
#   シード=3 個の互いに素な 4-mer（13bp 窓内 0-3/4-7/8-11）→ ≤2mm なら必ず 1 個完全一致（鳩の巣）。
#   ヒット後、アダプター内で左右に累計 mm≤2 のまま延長し最大一致長 ml を得る（上限 30）。
# 使い方: loose59.py <label> <out_tsv> [names_out] mate1=path1 mate2=path2 ...
#   names_out 指定時: ヒットリード名をファイルに追記（1 ライブラリー 1 ファイルは呼び出し側で分けること）
import gzip, sys, os, collections
from multiprocessing import Pool
TSOF = "AAGCAGTGGTATCAACGCAGAGTACATGGG"
def rc(s): return s[::-1].translate(str.maketrans("ACGT", "TGCA"))
TSOR = rc(TSOF)
ADAPS = (TSOF, TSOR)
WLEN = 13; MAXMM = 2; EDGE = 3; REGION = 50; WIN = 54
SEEDS = collections.defaultdict(list)
for ai, A in enumerate(ADAPS):
    for a0 in range(len(A) - WLEN + 1):
        for d in (0, 4, 8):
            SEEDS[A[a0+d:a0+d+4]].append((ai, a0, d))
SEEDS = dict(SEEDS)

def align_mm(rs, rlo, A, a0, ln):
    mm = 0
    for t in range(ln):
        if rs[rlo+t] != A[a0+t]: mm += 1
    return mm

def scan_read(s):
    L = len(s)
    if L < WLEN: return None
    best = None  # (ml, mm, p, side)
    ends = []
    if L <= 2*REGION:
        ends = [(0, L, "both")]
    else:
        ends = [(0, min(WIN, L), "5p"), (max(0, L-WIN), L, "3p")]
    for (g0, g1, side) in ends:
        w = s[g0:g1]
        for i in range(len(w) - 3):
            cand = SEEDS.get(w[i:i+4])
            if not cand: continue
            for (ai, a0, d) in cand:
                A = ADAPS[ai]
                p = g0 + i - d
                if p < 0 or p + WLEN > L: continue
                if p > REGION and p + WLEN < L - REGION: continue
                mm = align_mm(s, p, A, a0, WLEN)
                if mm > MAXMM: continue
                # 右延長（アダプター内で累計 mm<=2）
                e = WLEN; mml = mm
                while a0 + e < len(A) and p + e < L:
                    nm = mml + (0 if s[p+e] == A[a0+e] else 1)
                    if nm > MAXMM: break
                    mml = nm; e += 1
                # 左延長
                u = 0; mmu = mm
                while a0 - u - 1 >= 0 and p - u - 1 >= 0:
                    nm = mmu + (0 if s[p-u-1] == A[a0-u-1] else 1)
                    if nm > MAXMM: break
                    mmu = nm; u += 1
                ml = e + u; plo = p - u
                if best is None or ml > best[0]:
                    best = (ml, mm, plo, side)
    return best

def chunk_worker(args):
    path, start, size = args
    n = 0; nh = 0; nf5 = 0; nf3 = 0; nexact = 0
    hist = collections.Counter()
    names = []
    with gzip.open(path, "rb") as f:
        j = -1
        while True:
            h = f.readline()
            if not h: break
            s = f.readline().strip().decode(); f.readline(); f.readline()
            j += 1
            if j % size != start: continue
            n += 1
            b = scan_read(s)
            if b:
                ml, mm, p, side = b
                nh += 1; hist[ml] += 1
                if mm == 0: nexact += 1
                L = len(s)
                if p <= EDGE: nf5 += 1
                if p + ml >= L - EDGE: nf3 += 1
                if NAMES_OUT:
                    names.append(h.decode().split()[0][1:] + "\t" + s)
    return (n, nh, nf5, nf3, nexact, hist, names)

def file_chunks(path, nproc=14):
    return [(path, i, nproc) for i in range(nproc)]

NAMES_OUT = None
def _init(no):
    global NAMES_OUT
    NAMES_OUT = no

def main():
    global NAMES_OUT
    label, outp = sys.argv[1], sys.argv[2]
    names_out = None; mates = []
    for a in sys.argv[3:]:
        if a.startswith("names="): names_out = a[6:]
        else:
            m, pth = a.split("=", 1); mates.append((m, pth))
    rows = []
    for mate, path in mates:
        jobs = file_chunks(path)
        N = NH = F5 = F3 = EX = 0; H = collections.Counter(); NM = []
        with Pool(14, initializer=_init, initargs=(names_out,)) as pool:
            for (n, nh, nf5, nf3, nexact, hist, names) in pool.imap_unordered(chunk_worker, jobs):
                N += n; NH += nh; F5 += nf5; F3 += nf3; EX += nexact; H.update(hist)
                NM.extend(names)
        rows.append((label, mate, N, NH, F5, F3, EX,
                     round(NH/N*100, 4) if N else 0.0,
                     ";".join(f"{k}:{v}" for k, v in sorted(H.items()))))
        if names_out and NM:
            with open(names_out, "a") as fn:
                fn.writelines(NM)
    with open(outp, "a") as fo:
        for r in rows:
            fo.write("\t".join(map(str, r)) + "\n")
    print("LOOSE_DONE", label, flush=True)

if __name__ == "__main__":
    main()
