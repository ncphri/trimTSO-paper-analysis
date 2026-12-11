#!/usr/bin/env python3
# posclass53.py — ext53: 実データ（元10＋ Set B 10）残存リードの型分類
#   ＝ work/ext24/scripts/posclass24.py の classify/hits/full30 ロジック verbatim 流用・
#     アーム＝ none/x10/x11/ts_O8、実行＝ 1 呼出 1 (group,sample,arm)・マイト 2 本
# 引数: group sample arm r1path r2path out_tsv
# 書き込み: out_tsv（追記）のみ
import gzip, sys, os, collections
TSOF = "AAGCAGTGGTATCAACGCAGAGTACATGGG"
def rc(s): return s[::-1].translate(str.maketrans("ACGT", "TGCA"))
TSOR = rc(TSOF)
ADAPS = (TSOF, TSOR)
KM = {A[i:i+13] for A in ADAPS for i in range(18)}
EDGE = 3
REFMAP = {
 "S20260277-N_S1": "/tmp/cmt1129_6/ref/S20260277-N_S1_L001_AutoRef.fa",
 "S20260283-T_S7": "/tmp/two_stage/S20260283-T_S7_L001_ref.fa",
 "S20260289-C_S13": "/tmp/cmt1129_6/ref/S20260289-C_S13_L001_AutoRef.fa",
 "S20260313-T_S37": "/tmp/cmt1129_6/ref/S20260313-T_S37_L001_AutoRef.fa",
}
def load_gk(paths):
    GK = set()
    for p in paths:
        seq = []
        with open(p) as f:
            for ln in f:
                if not ln.startswith(">"): seq.append(ln.strip())
        r = "".join(seq).upper()
        for s in (r, rc(r)):
            for i in range(len(s) - 13): GK.add(s[i:i+14])
    return GK
ALLREFS = sorted(set(list(REFMAP.values()) + ["/tmp/two_stage/S20260315-T_S39_L001_ref.fa"]))
GK_POOL = load_gk(ALLREFS)
GK_BY_S = {s: load_gk([REFMAP[s]]) for s in REFMAP}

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

def classify(p, A, i, read, GK):
    L = len(read)
    t = 13
    while i + t < 30 and p + t < L and read[p+t] == A[i+t]: t += 1
    u = 0
    while i - u > 0 and p - u > 0 and read[p-u-1] == A[i-u-1]: u += 1
    ts, te, a0, a1 = p - u, p + t, i - u, i + t
    d = "F" if A is TSOF else "R"
    if ts <= EDGE:
        sub = "full" if (a0 == 0 and a1 == 30) else ("suf" if a0 > 0 else ("prediv" if a1 < 30 else "other"))
        return "at_5p", ts, te, a0, a1, d, sub, None
    if te >= L - EDGE:
        if a0 == 0 and a1 == 30: sub = "full"
        elif a1 == 30: sub = "suf"
        elif a0 == 0: sub = "pre"
        else: sub = "sufdiv"
        return "at_3p", ts, te, a0, a1, d, sub, None
    if ts <= 10: return "near5p_junk", ts, te, a0, a1, d, None, None
    tail = read[te:te+30]
    if any(tail[k:k+13] in KM for k in range(len(tail)-12)): c = "next_TSO"
    else:
        kk = 0
        for A2 in ADAPS:
            k = 0
            while k < len(tail) and k < 30 and tail[k] == A2[k]: k += 1
            kk = max(kk, k)
        if kk >= 13: c = "adapter_prefix"
        elif len(tail) >= 14 and tail[:14] in GK: c = "genome"
        elif a1 < 30: c = "diverged_mid"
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
            if q > EDGE and q + 30 < len(read) - EDGE: n += 1
            st = q + 1
    return n

group, S, arm, r1, r2, outp = sys.argv[1:7]
Sb = S[:-len("_L001")] if S.endswith("_L001") else S
GK = GK_BY_S.get(Sb, GK_POOL)
COLS = ["at_5p","near5p_junk","at_3p","internal:next_TSO","internal:adapter_prefix",
        "internal:genome","internal:diverged_mid","internal:polyA","internal:other"]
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
            c, ts, te, a0, a1, d, sb, tail = classify(hh[0][0], hh[0][1], hh[0][2], s, GK)
            cat[c] += 1
            if c == "at_5p": sub["p5_" + sb] += 1
            elif c == "at_3p": sub["p3_" + sb] += 1
    row = [group, S, arm, mate, ntot, nres] + [cat[c] for c in COLS] + [sub[s] for s in SUBS] + [f30]
    with open(outp, "a") as fo:
        fo.write("\t".join(map(str, row)) + "\n")
    print(f"{group} {S} {arm} {mate}: n={ntot} res={nres}", flush=True)
print(f"POSCLASS53_DONE {group} {S} {arm}", flush=True)
