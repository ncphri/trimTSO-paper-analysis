#!/usr/bin/env python3
# score39_blast.py — ext39 §3: blastn nt_viruses 4 アーム合流（none/x7/x10/x11）
#   レシピ = score32_blast.py（= score22.py 流用）と同一・x10 = ext32・x11 = ext39・他 = ext22
import collections, statistics, os, csv
B22 = "work/ext22"
B32 = "work/ext32"
B39 = "work/ext39"
B19 = "work/ext19"
D = "/home/ngsuser/DB/kraken2-db/k2_pluspf_20260226"
ARMS = ("none", "x7", "x10", "x11")
POOLS = ("poolA", "poolB")
parent = {}
for ln in open(f"{D}/nodes.dmp"):
    f = ln.split("\t|")
    parent[int(f[0])] = int(f[1])
def anc_set(t):
    s = set()
    while t in parent and t != parent[t]:
        t = parent[t]
        s.add(t)
    return s
def lineage(a, b):
    return a == b or b in anc_set(a) or a in anc_set(b)
subj_tax = {}
for _p in (f"{B22}/out/subj_taxids.tsv", f"{B32}/out/subj_taxids_x10_extra.tsv", f"{B39}/out/subj_taxids_x11_extra.tsv"):
    if not os.path.isfile(_p):
        continue
    for _ln in open(_p):
        _q = _ln.rstrip("\n").split("|")
        if len(_q) == 2 and _q[1].isdigit():
            subj_tax[_q[0]] = int(_q[1])
def acc_of(sseqid):
    if sseqid.startswith("gi|"):
        f = sseqid.split("|")
        return f[3] if len(f) >= 4 else sseqid
    return sseqid
def read_truth(pool):
    samp = set(l.strip() for l in open(f"{B22}/out/sample_{pool}.txt") if l.strip())
    tr = {}
    for ln in open(f"{B19}/{pool}/truth_{pool}.tsv"):
        if ln.startswith("readid"):
            continue
        rid, p, cls, tt, isv, il = ln.rstrip("\n").split("\t")
        if rid in samp:
            tr[rid] = (cls, int(tt), int(isv), int(il))
    return tr
TRUTH = {pool: read_truth(pool) for pool in POOLS}
def strip_mate(qid):
    return qid[:-3] if qid.endswith("_R1") or qid.endswith("_R2") else qid
def load_best_hits(pool, arm):
    best = {}
    base = B32 if arm == "x10" else (B39 if arm == "x11" else B22)
    path = f"{base}/blast/samp_{pool}_{arm}.tsv"
    if not os.path.isfile(path):
        return best
    with open(path) as f:
        for ln in f:
            p = ln.rstrip("\n").split("\t")
            if len(p) < 8:
                continue
            qid, sseq, pid, alen, ev, bs, slen, qlen = p[:8]
            rid = strip_mate(qid)
            bs = float(bs)
            if rid not in best or bs > best[rid][0]:
                best[rid] = (bs, sseq, float(pid), int(alen))
    return best
HITS = {(pool, arm): load_best_hits(pool, arm) for pool in POOLS for arm in ARMS}
rows = []
for pool in POOLS:
    for arm in ARMS:
        tr = TRUTH[pool]
        hits = HITS[(pool, arm)]
        n = len(tr)
        v_rids = [rid for rid, t in tr.items() if t[2] == 1]
        nv_rids = [rid for rid, t in tr.items() if t[2] == 0]
        v_hit = [rid for rid in v_rids if rid in hits]
        nv_hit = [rid for rid in nv_rids if rid in hits]
        ex = lin = mis = 0
        for rid in v_hit:
            bs, s, pid, alen = hits[rid]
            st = subj_tax.get(acc_of(s))
            tt = tr[rid][1]
            if st is None:
                mis += 1
            elif st == tt:
                ex += 1
            elif lineage(st, tt):
                lin += 1
            else:
                mis += 1
        vbs = [hits[rid][0] for rid in v_hit]
        nvbs = [hits[rid][0] for rid in nv_hit]
        rows.append({
            "pool": pool, "arm": arm, "n_reads": n,
            "n_virus_truth": len(v_rids), "n_virus_hit": len(v_hit),
            "virus_hit_pct": round(100.0 * len(v_hit) / max(1, len(v_rids)), 2),
            "virus_exact": ex, "virus_lineage": lin, "virus_mis": mis,
            "virus_exact_pct": round(100.0 * ex / max(1, len(v_rids)), 2),
            "virus_lineage_pct": round(100.0 * (ex + lin) / max(1, len(v_rids)), 2),
            "mean_best_bits_vhit": round(statistics.mean(vbs), 2) if vbs else 0,
            "median_best_bits_vhit": round(statistics.median(vbs), 2) if vbs else 0,
            "n_nonvirus_truth": len(nv_rids), "n_false_hit": len(nv_hit),
            "false_hit_pct": round(100.0 * len(nv_hit) / max(1, len(nv_rids)), 3),
            "mean_bits_false": round(statistics.mean(nvbs), 2) if nvbs else 0,
            "max_bits_false": round(max(nvbs), 2) if nvbs else 0,
        })
with open(f"{B39}/out/score39blast_overall.tsv", "w", newline="") as o:
    w = csv.DictWriter(o, fieldnames=list(rows[0].keys()), delimiter="\t")
    w.writeheader(); w.writerows(rows)
cc = collections.defaultdict(lambda: [0, 0, 0, 0.0])
cl_all = collections.defaultdict(lambda: [0, 0])
cl_bits = collections.defaultdict(list)
BUCKETS = [(0, 0), (1, 30), (31, 60), (61, 100), (101, 200), (201, 260), (261, 301)]
def bucket(il):
    for i, (lo, hi) in enumerate(BUCKETS):
        if lo <= il <= hi:
            return i
    return len(BUCKETS) - 1
def blabel(i):
    lo, hi = BUCKETS[i]
    return f"{lo}-{hi}"
for pool in POOLS:
    for arm in ARMS:
        tr = TRUTH[pool]; hits = HITS[(pool, arm)]
        for rid, (cls, tt, isv, il) in tr.items():
            bi = bucket(il)
            if isv == 1:
                c = cc[(pool, arm, cls, bi)]
                c[0] += 1
                if rid in hits:
                    c[1] += 1
                    c[3] += hits[rid][0]
                    st = subj_tax.get(acc_of(hits[rid][1]))
                    if st == tt:
                        c[2] += 1
            else:
                c = cl_all[(pool, arm, cls)]
                c[0] += 1
                if rid in hits:
                    c[1] += 1
                    cl_bits[(pool, arm, cls)].append(hits[rid][0])
with open(f"{B39}/out/score39blast_cross_virus.tsv", "w") as o:
    o.write("pool\tarm\tclass\tins_bucket\tn\thit\thit_pct\texact\tpct_exact_of_v\tnohit\tmean_bits_of_hit\n")
    for (pool, arm, cls, bi), c in sorted(cc.items()):
        n, h, e, bs = c
        o.write(f"{pool}\t{arm}\t{cls}\t{blabel(bi)}\t{n}\t{h}\t{100.0*h/max(1,n):.2f}\t{e}\t{100.0*e/max(1,n):.2f}\t{n-h}\t{bs/h if h else 0:.2f}\n")
with open(f"{B39}/out/score39blast_falsehost.tsv", "w") as o:
    o.write("pool\tarm\tclass\tn\tfalse_hit\tfalse_pct\tmean_bits\tmax_bits\n")
    for (pool, arm, cls), c in sorted(cl_all.items()):
        bits = cl_bits[(pool, arm, cls)]
        o.write(f"{pool}\t{arm}\t{cls}\t{c[0]}\t{c[1]}\t{100.0*c[1]/max(1,c[0]):.3f}\t{(statistics.mean(bits) if bits else 0):.2f}\t{(max(bits) if bits else 0):.2f}\n")
with open(f"{B39}/out/score39blast_delta_bits.tsv", "w") as o:
    o.write("pool\tarm_vs\tn_both_hit\tdelta_mean\tdelta_median\tdelta_p05\tdelta_p95\tn_down_gt10\tn_up_gt10\n")
    for pool in POOLS:
        tr = TRUTH[pool]
        for arm in ARMS:
            if arm == "none":
                continue
            a, b = HITS[(pool, "none")], HITS[(pool, arm)]
            ds = [b[r][0] - a[r][0] for r in tr if r in a and r in b]
            if not ds:
                continue
            ds.sort()
            q = lambda p: ds[min(len(ds) - 1, int(p * len(ds)))]
            o.write(f"{pool}\t{arm}_vs_none\t{len(ds)}\t{statistics.mean(ds):.2f}\t{statistics.median(ds):.2f}\t{q(0.05):.2f}\t{q(0.95):.2f}\t{sum(1 for d in ds if d < -10)}\t{sum(1 for d in ds if d > 10)}\n")
with open(f"{B39}/out/score39blast_delta_bits_virus.tsv", "w") as o:
    o.write("pool\tarm_vs\tclass\tn_both_hit\tdelta_mean\tdelta_median\n")
    for pool in POOLS:
        tr = TRUTH[pool]
        for arm in ARMS:
            if arm == "none":
                continue
            a, b = HITS[(pool, "none")], HITS[(pool, arm)]
            dd = collections.defaultdict(list)
            for r, (cls, tt, isv, il) in tr.items():
                if isv == 1 and r in a and r in b:
                    dd[cls].append(b[r][0] - a[r][0])
            for cls in sorted(dd):
                ds = dd[cls]
                o.write(f"{pool}\t{arm}_vs_none\t{cls}\t{len(ds)}\t{statistics.mean(ds):.2f}\t{statistics.median(ds):.2f}\n")
with open(f"{B39}/out/score39blast_false_detail.tsv", "w") as o:
    o.write("pool\tarm\treadid\tclass\ttruth_taxid\tinsert_len\tsseqid\tbitscore\tpident\talen\n")
    for pool in POOLS:
        for arm in ARMS:
            tr = TRUTH[pool]; hits = HITS[(pool, arm)]
            for rid, (cls, tt, isv, il) in sorted(tr.items()):
                if isv == 0 and rid in hits:
                    bs, s, pid, alen = hits[rid]
                    o.write(f"{pool}\t{arm}\t{rid}\t{cls}\t{tt}\t{il}\t{s}\t{bs}\t{pid}\t{alen}\n")
with open(f"{B39}/out/score39blast_mis_detail.tsv", "w") as o:
    o.write("pool\tarm\treadid\tclass\ttruth_taxid\tsubj\tpid\tbitscore\n")
    for pool in POOLS:
        for arm in ARMS:
            tr = TRUTH[pool]; hits = HITS[(pool, arm)]
            for rid, (cls, tt, isv, il) in sorted(tr.items()):
                if isv == 1 and rid in hits:
                    bs, s, pid, alen = hits[rid]
                    st = subj_tax.get(acc_of(s))
                    if st is None or not lineage(st, tt):
                        o.write(f"{pool}\t{arm}\t{rid}\t{cls}\t{tt}\t{s}\t{pid}\t{bs}\n")
print("score39blast done")
