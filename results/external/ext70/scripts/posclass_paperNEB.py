#!/usr/bin/env python3
# posclass59.py — ext53 posclass53.py の GK 依存除去版（再走再現確認用）
#   classify/hits/full30 ロジックは verbatim。GK（ゲノム 14-mer）は internal:genome 副分類のみに
#   使用されるため、内部型の genome/other 区分のみ 'genome?' に統合（終端結合部 at_5p/at_3p・
#   res13 総残存・full30int には影響ゼロ）。
# 引数: label arm r1path r2path out_tsv
import gzip, sys, collections
# paper variant NEB (ext70): SSP pair
TSOF = "GCTAATCATTGCAAGCAGTGGTATCAACGCAGAGTACATGGG"
def rc(s): return s[::-1].translate(str.maketrans("ACGT", "TGCA"))
TSOR = rc(TSOF)
ADAPS = (TSOF, TSOR)
KM = {A[i:i+13] for A in ADAPS for i in range(len(A)-12)}
EDGE = 3

def hits(read):
    out = []
    for A in ADAPS:
        for i in range(18):
            w = A[i:i+13]
            st = 0
            while True:
                p = read.find(w, st)
                if p < 0: break
                out.append((p, A, i)); st = p + 1
    return out

def classify(p, A, i, read):
    L = len(read)
    t = 13
    while i + t < len(A) and p + t < L and read[p+t] == A[i+t]: t += 1
    u = 0
    while i - u > 0 and p - u > 0 and read[p-u-1] == A[i-u-1]: u += 1
    ts, te, a0, a1 = p - u, p + t, i - u, i + t
    d = "F" if A is TSOF else "R"
    if ts <= EDGE:
        sub = "full" if (a0 == 0 and a1 == len(A)) else ("suf" if a0 > 0 else ("prediv" if a1 < len(A) else "other"))
        return "at_5p", ts, te, a0, a1, d, sub, None
    if te >= L - EDGE:
        if a0 == 0 and a1 == len(A): sub = "full"
        elif a1 == len(A): sub = "suf"
        elif a0 == 0: sub = "pre"
        else: sub = "sufdiv"
        return "at_3p", ts, te, a0, a1, d, sub, None
    if ts <= 10: return "near5p_junk", ts, te, a0, a1, d, None, None
    tail = read[te:te+len(A)]
    if any(tail[k:k+13] in KM for k in range(len(tail)-12)): c = "next_TSO"
    else:
        kk = 0
        for A2 in ADAPS:
            k = 0
            while k < len(tail) and k < len(A2) and tail[k] == A2[k]: k += 1
            kk = max(kk, k)
        if kk >= 13: c = "adapter_prefix"
        elif a1 < len(A): c = "diverged_mid"
        elif len(tail) >= 12 and tail[:12].count("A") >= 8: c = "polyA"
        else: c = "other"
    return "internal:"+c, ts, te, a0, a1, d, None, tail

def full30_internal(read):
    n = 0
    for A in ADAPS:
        st = 0
        while True:
            q = read.find(A, st)
            if q < 0: break
            if q > EDGE and q + len(A) < len(read) - EDGE: n += 1
            st = q + 1
    return n

label, arm, r1, r2, outp = sys.argv[1:6]
COLS = ["at_5p","near5p_junk","at_3p","internal:next_TSO","internal:adapter_prefix",
        "internal:diverged_mid","internal:polyA","internal:other"]
SUBS = ["p5_full","p5_suf","p5_prediv","p3_full","p3_suf","p3_pre","p3_sufdiv"]
for mate, path in (("R1", r1), ("R2", r2)):
    ntot = nres = f30 = 0
    cat = collections.Counter(); sub = collections.Counter()
    with gzip.open(path, "rt") as f:
        while True:
            h = f.readline()
            if not h: break
            s = f.readline().strip(); f.readline(); f.readline()
            L = len(s)
            ntot += 1
            if L < 13: continue
            hh = hits(s)
            if not hh: continue
            nres += 1
            if full30_internal(s): f30 += 1
            hh.sort()
            c, ts, te, a0, a1, d, sb, tail = classify(hh[0][0], hh[0][1], hh[0][2], s)
            cat[c] += 1
            if c == "at_5p": sub["p5_" + sb] += 1
            elif c == "at_3p": sub["p3_" + sb] += 1
    row = [label, arm, mate, ntot, nres] + [cat[c] for c in COLS] + [sub[s] for s in SUBS] + [f30]
    with open(outp, "a") as fo:
        fo.write("\t".join(map(str, row)) + "\n")
    print(f"{label} {arm} {mate}: n={ntot} res={nres}", flush=True)
print("POSCLASS59_DONE", label, arm, flush=True)
