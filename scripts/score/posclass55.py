#!/usr/bin/env python3
# posclass55.py — ext55（posclass51.py 流用・arms=none/trimTSO/x10/x11・書き込み=work/ext55/out/ のみ）
#   none/x10/x11 = work/ext51/out_real/（読み取りのみ）、trimTSO = work/ext55/out_real/
# posclass24.py — x7 / x9 / x10 / E の res13 リード位置分類・元10サンプル（posclass16.py と同一ロジック・x10 アーム追加・ext24）
# 窓 = 厳密 13mer (range(18))・EDGE=3。分類: at_5p / at_3p / near5p_junk / internal:{next_TSO,adapter_prefix,genome,diverged_mid,polyA,other}
# 加えて 5'端/3'端 の内部構造 (full / suf / pre-div) と a1/a0 hist、内部 other/diverged の top-tail。
# 書き込み = work/ext24/ のみ。引数: 実行サンプルリスト（省略時 全10）
import gzip, sys, os, collections
TSOF = "AAGCAGTGGTATCAACGCAGAGTACATGGG"
def rc(s): return s[::-1].translate(str.maketrans("ACGT", "TGCA"))
TSOR = rc(TSOF)
ADAPS = (TSOF, TSOR)
KM = {A[i:i+13] for A in ADAPS for i in range(18)}
EDGE = 3
IN = "/tmp/tsoreal2/in"
C6 = "work/ext6"
SAMPLES = ["S20260320-T_S44_L001","S20260318-T_S42_L001","S20260299-U_S23_L001"]
# ゲノム参照: サンプル別 AutoRef / two_stage ref（無ければ全参照プールで genome_pool 判定）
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
print(f"pool refs={len(ALLREFS)} GK_pool14={len(GK_POOL)}", flush=True)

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
        elif a1 == 30: sub = "suf"                 # 後方断片 flush (a0>0)
        elif a0 == 0: sub = "pre"                  # 前方断片 flush (a1<30)
        else: sub = "sufdiv"                       # 後方断片+途中分歧 (a0>0, a1<30)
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

W51 = "work/ext51"
W55 = "work/ext55"
ARMS = [("none", f"{W51}/out_real/{{S}}_none_R{{m}}.fastq.gz"),
        ("trimTSO", f"{W55}/out_real/{{S}}_trimTSO_R{{m}}.fastq.gz"),
        ("x10", f"{W51}/out_real/{{S}}_x10_R{{m}}.fastq.gz"),
        ("x11", f"{W51}/out_real/{{S}}_x11_R{{m}}.fastq.gz")]
sel = sys.argv[1:] if len(sys.argv) > 1 else SAMPLES
COLS = ["at_5p","near5p_junk","at_3p","internal:next_TSO","internal:adapter_prefix",
        "internal:genome","internal:diverged_mid","internal:polyA","internal:other"]
SUBS = ["p5_full","p5_suf","p5_prediv","p3_full","p3_suf","p3_pre","p3_sufdiv"]
outf = open("work/ext55/out/posclass55_counts.tsv", "w")
outf.write("sample\tarm\tmate\tn_total\tn_res13\t" + "\t".join(COLS) + "\t" + "\t".join(SUBS) + "\tfull30int\n")
g_a1hist = collections.defaultdict(collections.Counter)   # (arm,side)->Counter a1/a0
g_tails = collections.defaultdict(collections.Counter)    # (arm)->Counter tail
for S in sel:
    GK = GK_BY_S.get(S, GK_POOL)
    for arm, pat in ARMS:
        for mate in ("R1", "R2"):
            p = pat.format(S=S, m=mate[-1])
            if not os.path.exists(p):
                print(f"MISSING {p}", flush=True); continue
            ntot = nres = f30 = 0
            cat = collections.Counter(); sub = collections.Counter()
            with gzip.open(p, "rt") as f:
                while True:
                    h = f.readline()
                    if not h: break
                    s = f.readline().strip(); f.readline(); f.readline()
                    L = len(s)
                    if L < 13: ntot += 1; continue
                    ntot += 1
                    hh = hits(s)
                    if not hh: continue
                    nres += 1
                    if full30_internal(s): f30 += 1
                    hh.sort()
                    c, ts, te, a0, a1, d, sb, tail = classify(hh[0][0], hh[0][1], hh[0][2], s, GK)
                    cat[c] += 1
                    if c == "at_5p":
                        sub["p5_" + sb] += 1
                        if sb == "prediv": g_a1hist[(arm, "p5_prediv_a1")][a1] += 1
                        if sb == "suf": g_a1hist[(arm, "p5_suf_a0")][a0] += 1
                    elif c == "at_3p":
                        sub["p3_" + sb] += 1
                        if sb == "suf": g_a1hist[(arm, "p3_suf_a0")][a0] += 1
                        if sb == "sufdiv": g_a1hist[(arm, "p3_sufdiv_a1")][a1] += 1
                        if sb == "pre": g_a1hist[(arm, "p3_pre_a1")][a1] += 1
                    if c in ("internal:other", "internal:diverged_mid") and tail:
                        g_tails[arm][tail[:25]] += 1
            row = [S, arm, mate, ntot, nres] + [cat[c] for c in COLS] + [sub[s] for s in SUBS] + [f30]
            outf.write("\t".join(map(str, row)) + "\n"); outf.flush()
            print(f"{S} {arm} {mate}: n={ntot} res={nres} ({100*nres/ntot:.2f}%)", flush=True)
    print(f"### {S} done {__import__('datetime').datetime.now().isoformat()}", flush=True)
outf.close()
print("=== global a1/a0 histograms (per arm) ===")
for k in sorted(g_a1hist):
    h = g_a1hist[k]
    print(f"{k[0]} {k[1]}: " + " ".join(f"{a}:{n}" for a, n in sorted(h.items(), key=lambda x: -x[1])[:14]))
print("=== top tails (per arm) ===")
for arm in ("none", "trimTSO", "x10", "x11"):
    print(f"TOP-TAILS {arm}: " + " || ".join(f"{t}×{n}" for t, n in g_tails[arm].most_common(12)))
print("POSCLASS55_DONE", flush=True)