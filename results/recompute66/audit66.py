#!/usr/bin/env python3
# audit66.py — ext66: 「16,378 本」手順の除去後データ再計算（内部監査ロジック verbatim・入力差替＝内部アーカイブに原本）
#   16,378 の元リスト（ext34 two_stage/O8・ext53 detail）は .32 再起動で消失済みのため、
#   同一手順（x10 段1 → 5' のみ -O 8 段2 → at_5p 残存全件監査 → trimTSO/redacted 除去判定）を
#   除去後データ（work/ext66）で再実行する。
#   GK（AutoRef ゲノム 14-mer）は元ファイル消失 → cont_class の genome/other 区分のみ 'genome?' に統合
#   （型（A/B/D5）と除去判定には影響ゼロ・ext59 posclass62 同一方針・正直記録）。
# 読み取り: work/ext66/{ts8,out}  書き込み: work/ext66/out/
import gzip, collections
TSOF = "AAGCAGTGGTATCAACGCAGAGTACATGGG"
def rc(s): return s[::-1].translate(str.maketrans("ACGT", "TGCA"))
TSOR = rc(TSOF)
ADAPS = (TSOF, TSOR)
KM = {A[i:i+13] for A in ADAPS for i in range(18)}
EDGE = 3
W = "work/ext66"
ORIG = ["20220010_S2","20220011_S3","20220012_S4","NC_S96","S20260175-T_S1",
        "S20260176-F_S2","S20260277-N_S1","S20260283-T_S7","S20260289-C_S13","S20260313-T_S37"]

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

def extend(p, A, i, read):
    L = len(read); t = 13
    while i + t < 30 and p + t < L and read[p+t] == A[i+t]: t += 1
    u = 0
    while i - u > 0 and p - u > 0 and read[p-u-1] == A[i-u-1]: u += 1
    return p - u, p + t, i - u, i + t   # ts te a0 a1

def cont_class(read, te, a1, GK):
    tail = read[te:te+30]
    if not tail: return "adapter_only"
    if any(tail[k:k+13] in KM for k in range(len(tail)-12)): return "next_TSO"
    kk = 0
    for A2 in ADAPS:
        k = 0
        while k < len(tail) and k < 30 and tail[k] == A2[k]: k += 1
        kk = max(kk, k)
    if kk >= 13: return "adapter_prefix"
    if GK and len(tail) >= 14 and tail[:14] in GK: return "genome"
    if a1 < 30: return "diverged_mid"
    if len(tail) >= 12 and tail[:12].count("A") >= 8: return "polyA"
    return "other_insert"   # GK 消失のため genome 区分は不可（other_insert に統合・正直記録）

def anchor5p(read):
    if len(read) < 13: return False
    hh = hits(read)
    if not hh: return False
    hh.sort()
    ts, te, a0, a1 = extend(hh[0][0], hh[0][1], hh[0][2], read)
    return ts <= EDGE

def load_targets(path, want_ids):
    d = {}
    with gzip.open(path, "rt") as f:
        while True:
            h = f.readline()
            if not h: break
            s = f.readline().strip(); f.readline(); f.readline()
            rid = h[1:].split()[0].rsplit("/", 1)[0]
            if rid in want_ids: d[rid] = s
    return d

OUT = f"{W}/out"
det = open(f"{OUT}/resid66_detail.tsv", "w")
det.write("sample\tmate\treadid\ttype\tsub\ta0\ta1\tfrag_len\tcont\t"
          "in_P\tP_5p_anchor\tin_E\tE_5p_anchor\tremoved_by_P\tremoved_by_E\n")
tot = collections.Counter(); bytype = collections.Counter()
rem = collections.defaultdict(collections.Counter)
cont_c = collections.Counter()
GK = None
ARMS = {"trimTSO": f"{W}/out/{{S}}_trimTSO_R{{m}}.fastq.gz",
        "redacted": f"{W}/out/{{S}}_redacted_R{{m}}.fastq.gz"}
for S in ORIG:
    for m in (1, 2):
        mate = f"R{m}"
        targets = {}
        o8 = f"{W}/ts8/{S}_{mate}.fastq.gz"
        with gzip.open(o8, "rt") as f:
            while True:
                h = f.readline()
                if not h: break
                s = f.readline().strip(); f.readline(); f.readline()
                if len(s) < 13: continue
                hh = hits(s)
                if not hh: continue
                hh.sort()
                ts, te, a0, a1 = extend(hh[0][0], hh[0][1], hh[0][2], s)
                if ts > EDGE: continue
                rid = h[1:].split()[0].rsplit("/", 1)[0]
                sub = "full" if (a0 == 0 and a1 == 30) else ("suf" if a0 > 0 else ("prediv" if a1 < 30 else "other"))
                typ = {"full": "D5_full", "suf": "B_p5_suf", "prediv": "A_p5_prediv", "other": "p5_other"}[sub]
                targets[rid] = (typ, "p5_" + sub, a0, a1, te - ts, cont_class(s, te, a1, GK))
        armres = {}
        for A, pat in ARMS.items():
            seqs = load_targets(pat.format(S=S, m=m), set(targets))
            armres[A] = {rid: ("absent" if rid not in seqs else "present",
                               anchor5p(seqs[rid]) if rid in seqs else False) for rid in targets}
        for rid, (typ, sub, a0, a1, flen, cont) in sorted(targets.items()):
            rv = {A: (armres[A][rid][0] == "absent" or not armres[A][rid][1]) for A in ARMS}
            row = [S, mate, rid, typ, sub, a0, a1, flen, cont,
                   1 if armres["trimTSO"][rid][0] == "present" else 0,
                   "yes" if armres["trimTSO"][rid][1] else "no",
                   1 if armres["redacted"][rid][0] == "present" else 0,
                   "yes" if armres["redacted"][rid][1] else "no",
                   int(rv["trimTSO"]), int(rv["redacted"])]
            det.write("\t".join(map(str, row)) + "\n")
            tot["n"] += 1; bytype[typ] += 1; cont_c[(typ, cont)] += 1
            for A in ARMS:
                rem[typ][("rm_" if rv[A] else "keep_") + A] += 1
    print(f"AUDIT66 {S} done cum_n={tot['n']}", flush=True)
det.close()
print("TOTAL at_5p resid (post-removal) =", tot["n"])
with open(f"{OUT}/resid66_summary.tsv", "w") as f:
    f.write("section\tkey\tn\tpct_of_resid\trm_trimTSO\trm_trimTSO_pct\trm_redacted\tkeep_redacted\n")
    for t in sorted(bytype):
        c = rem[t]; n = bytype[t]
        f.write(f"type\t{t}\t{n}\t{100.0*n/tot['n']:.2f}\t{c['rm_P']}\t{100.0*c['rm_P']/n:.2f}\t{c['rm_E']}\t{c['keep_E']}\n")
    c_all = collections.Counter()
    for t in rem: c_all.update(rem[t])
    n = tot["n"]
    f.write(f"type\tTOTAL\t{n}\t100.00\t{c_all['rm_P']}\t{100.0*c_all['rm_P']/n:.2f}\t{c_all['rm_E']}\t{c_all['keep_E']}\n")
    for (t, cn) in sorted(cont_c):
        n2 = cont_c[(t, cn)]
        f.write(f"type_cont\t{t}|{cn}\t{n2}\t{100.0*n2/tot['n']:.2f}\t\t\t\t\n")
print(open(f"{OUT}/resid66_summary.tsv").read())
print("AUDIT66_DONE", flush=True)
