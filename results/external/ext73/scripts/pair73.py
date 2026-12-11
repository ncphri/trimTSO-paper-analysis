#!/usr/bin/env python3
# pair73.py — ext73: ①トリム前後リード長分布（分位）②TSO 痕跡なしリードの誤切断
# usage: pair73.py <none_fp_in.fq.gz> <armA_trimTSO_RLB.fq.gz> <armB_x10_RLB.fq.gz> <sample> <mate> <out_prefix>
# 出力: <out_prefix>_len.tsv（3 arm の長さ分布） / <out_prefix>_cut.tsv（trace別 変化分類）
import gzip, sys, re
none_p, armA_p, armB_p, S, MATE, OUT = sys.argv[1:7]

# RLB 候補（ext70 decision/scan70c と同一配列）＋ RT 19bp
CANDS = {
    "paperRLBtso":   "GCTAATCATTGCTTTTTCGTGCGCCGCTTCAACATGGG",
    "paperRLBtsorc": "CCCATGTTGAAGCGGCGCACGAAAAAGCAATGATTAGC",
    "paperRLBrt":    "TTTTTCGTGCGCCGCTTCAAC",
}
def rc(s): return s.translate(str.maketrans("ACGT", "TGCA"))[::-1]
K13 = set()
for a in CANDS.values():
    for x in (a[:13], a[-13:]):
        K13.add(x); K13.add(rc(x))
pat = re.compile("|".join(sorted(K13)))

def openc(p): return gzip.open(p, "rt")

# ---- pass 1: none（fp_in）: 長さ分布 + 全リード name->(trace, seq)
lens_none = {}
store = {}
n_none = 0
with openc(none_p) as f:
    while True:
        h = f.readline()
        if not h: break
        s = f.readline().strip(); f.readline(); f.readline()
        name = h.split(None, 1)[0][1:]
        n_none += 1
        lens_none[len(s)] = lens_none.get(len(s), 0) + 1
        store[name] = (1 if pat.search(s) else 0, s)

# ---- pass 2/3: 各 arm
def scan_arm(p, armlabel):
    lens = {}
    n = 0
    seen = set()
    # trace別: unchanged / shortened / lengthened / changed_same_len
    cnt = {0: {"unchanged":0,"shortened":0,"lengthened":0,"same_len_diff":0},
           1: {"unchanged":0,"shortened":0,"lengthened":0,"same_len_diff":0}}
    deltas = {0: [], 1: []}   # 変化したリードの Δlen(none->arm)
    with openc(p) as f:
        while True:
            h = f.readline()
            if not h: break
            s = f.readline().strip(); f.readline(); f.readline()
            name = h.split(None, 1)[0][1:]
            n += 1
            lens[len(s)] = lens.get(len(s), 0) + 1
            if name in store:
                seen.add(name)
                tr, old = store[name]
                if s == old:
                    cnt[tr]["unchanged"] += 1
                else:
                    d = len(s) - len(old)
                    cnt[tr]["shortened" if d < 0 else ("lengthened" if d > 0 else "same_len_diff")] += 1
                    deltas[tr].append(d)
    dropped = {0:0, 1:0}
    for name, (tr, old) in store.items():
        if name not in seen: dropped[tr] += 1
    return armlabel, n, lens, cnt, dropped, deltas

def pct(counter, q):
    total = sum(counter.values())
    if total == 0: return 0
    target = total * q
    run = 0
    for L in sorted(counter):
        run += counter[L]
        if run >= target: return L
    return max(counter)

def stats(name, counter):
    total = sum(counter.values())
    if total == 0: total = 1
    mean = sum(k*v for k, v in counter.items()) / total
    return dict(arm=name, n=total, mean=round(mean,2),
                p05=pct(counter,0.05), p20=pct(counter,0.20), p40=pct(counter,0.40),
                p50=pct(counter,0.50), p60=pct(counter,0.60), p80=pct(counter,0.80),
                p95=pct(counter,0.95), min=min(counter) if counter else 0,
                max=max(counter) if counter else 0)

rows_len = []
rows_cut = []
for p, lab in ((none_p, "none"), (armA_p, "trimTSO_RLB"), (armB_p, "x10_RLB")):
    if lab == "none":
        rows_len.append(stats(lab, lens_none))
        continue
    armlabel, n, lens, cnt, dropped, deltas = scan_arm(p, lab)
    rows_len.append(stats(armlabel, lens))
    n_trace = sum(1 for v in store.values() if v[0] == 1)
    n_notr = n_none - n_trace
    for tr, tag in ((0, "noTSO"), (1, "TSO")):
        c = cnt[tr]; dl = deltas[tr]
        base = (n_notr if tr == 0 else n_trace)
        mean_d = round(sum(dl)/len(dl), 2) if dl else 0.0
        p50_d = sorted(dl)[len(dl)//2] if dl else 0
        rows_cut.append(dict(sample=S, mate=MATE, arm=armlabel, read_class=tag,
            base_n=base, present=base - dropped[tr], dropped=dropped[tr],
            unchanged=c["unchanged"], shortened=c["shortened"],
            lengthened=c["lengthened"], same_len_diff=c["same_len_diff"],
            changed_pct=round(100.0*(c["shortened"]+c["lengthened"]+c["same_len_diff"]+dropped[tr])/max(base,1),4),
            mean_delta_len=mean_d, p50_delta_len=p50_d))

with open(OUT + "_len.tsv", "w") as f:
    cols = ["sample","mate"] + list(rows_len[0].keys())
    f.write("\t".join(cols) + "\n")
    for r in rows_len:
        f.write("\t".join([S, MATE] + [str(r[k]) for k in rows_len[0]]) + "\n")
with open(OUT + "_cut.tsv", "w") as f:
    cols = list(rows_cut[0].keys())
    f.write("\t".join(cols) + "\n")
    for r in rows_cut:
        f.write("\t".join(str(r[k]) for k in cols) + "\n")
print(f"DONE {S} {MATE} n_none={n_none} n_trace={sum(1 for v in store.values() if v[0]==1)} rc=0", flush=True)
