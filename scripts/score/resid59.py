#!/usr/bin/env python3
# resid59.py — ext59 Phase3: 16,378 本再導出＋ trimTSO 出力での独立基準②照合
# mode=extract <stage2_out_gz> <out_names>  : posclass first-hit at_5p リード名抽出（16,378 相当）
# mode=check   <TSO_out_gz> <names_file>      : trimTSO 出力で同名リードを走査し、
#     ① posclass（13mer exact first-hit・at_5p/at_3p）② 緩い誤差（13bp≤2mm 両端）のヒット数を出力
import gzip, sys, collections
TSOF = "AAGCAGTGGTATCAACGCAGAGTACATGGG"
def rc(s): return s[::-1].translate(str.maketrans("ACGT", "TGCA"))
TSOR = rc(TSOF)
ADAPS = (TSOF, TSOR)
EDGE = 3; WLEN = 13; MAXMM = 2; WIN = 54; REGION = 50
SEEDS = collections.defaultdict(list)
for ai, A in enumerate(ADAPS):
    for a0 in range(len(A) - WLEN + 1):
        for d in (0, 4, 8):
            SEEDS[A[a0+d:a0+d+4]].append((ai, a0, d))
SEEDS = dict(SEEDS)

def hits(read):
    out = []
    for A in ADAPS:
        for i in range(18):
            w = A[i:i+13]; st = 0
            while True:
                p = read.find(w, st)
                if p < 0: break
                out.append((p, A, i)); st = p + 1
    return out

def first_class(p, A, i, read):
    L = len(read); t = 13
    while i + t < 30 and p + t < L and read[p+t] == A[i+t]: t += 1
    u = 0
    while i - u > 0 and p - u > 0 and read[p-u-1] == A[i-u-1]: u += 1
    ts, te = p - u, p + t
    if ts <= EDGE: return "at_5p"
    if te >= L - EDGE: return "at_3p"
    return "other"

def loose_best(s):
    L = len(s)
    if L < WLEN: return None
    best = None
    ends = [(0, L, "both")] if L <= 2*REGION else [(0, min(WIN, L), "5p"), (max(0, L-WIN), L, "3p")]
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
                ml = e + u
                if best is None or ml > best[0]: best = (ml, mm, p-u)
    return best

mode = sys.argv[1]
if mode == "extract":
    inp, outn = sys.argv[2], sys.argv[3]
    n = nres = n5 = 0
    with gzip.open(inp, "rt") as f, open(outn, "a") as fo:
        while True:
            h = f.readline()
            if not h: break
            s = f.readline().strip(); f.readline(); f.readline()
            n += 1
            if len(s) < 13: continue
            hh = hits(s)
            if not hh: continue
            nres += 1
            hh.sort()
            c = first_class(hh[0][0], hh[0][1], hh[0][2], s)
            if c == "at_5p":
                n5 += 1
                fo.write(h.split()[0][1:] + "\n")
    print(f"EXTRACT {inp}: n={n} res={nres} at_5p={n5}", flush=True)
elif mode == "check":
    inp, namesf = sys.argv[2], sys.argv[3]
    want = set(x.strip() for x in open(namesf) if x.strip())
    found = cls5 = cls3 = loose_hit = 0
    miss = 0
    loose_out = sys.argv[4] if len(sys.argv) > 4 else None
    lo = open(loose_out, "a") if loose_out else None
    with gzip.open(inp, "rt") as f:
        while True:
            h = f.readline()
            if not h: break
            s = f.readline().strip(); f.readline(); f.readline()
            nm = h.split()[0][1:]
            if nm not in want: continue
            found += 1
            if len(s) >= 13:
                hh = hits(s)
                if hh:
                    hh.sort()
                    c = first_class(hh[0][0], hh[0][1], hh[0][2], s)
                    if c == "at_5p": cls5 += 1
                    elif c == "at_3p": cls3 += 1
            b = loose_best(s)
            if b:
                loose_hit += 1
                if lo: lo.write(f"{nm}\t{b[0]}\t{b[1]}\t{b[2]}\t{s}\n")
    miss = len(want) - found
    print(f"CHECK {inp}: want={len(want)} found={found} miss={miss} at_5p={cls5} at_3p={cls3} loose_hit={loose_hit}", flush=True)
