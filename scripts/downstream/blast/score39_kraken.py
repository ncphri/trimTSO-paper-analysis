#!/usr/bin/env python3
# score39_kraken.py — ext39 §2: kraken2 4 アーム合流（none/x7/x10/x11）正解ベース採点
#   レシピ = score32_kraken.py（= score19.py 流用）と同一・x10 = ext32 既存 runs・x11 = ext39 新規 runs
# 判定基準 = score19/score32 と同一（exact/lineage/mis/unc・D04_t3dimer は junk 別計上）
import gzip, collections, math
B19 = "work/ext19"
B32 = "work/ext32"
B39 = "work/ext39"
ARMS = ("none", "x7", "x10", "x11")
def _k2p(pool, arm):
    if arm == "x10": return f"{B32}/k2/{pool}__{arm}"
    if arm == "x11": return f"{B39}/k2/{pool}__{arm}"
    return f"{B19}/k2/{pool}__{arm}"
def _trimp(pool, arm, R):
    if arm == "x10": return f"{B32}/trim/{pool}_{arm}_R{R}.fastq.gz"
    if arm == "x11": return f"{B39}/trim/{pool}_{arm}_R{R}.fastq.gz"
    return f"{B19}/trims/{pool}/SYN_{pool}_{arm}_R{R}.fastq.gz"
D = "/home/ngsuser/DB/kraken2-db/k2_pluspf_20260226"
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
def read_truth(pool):
    tr = {}
    for ln in open(f"{B19}/{pool}/truth_{pool}.tsv"):
        if ln.startswith("readid"):
            continue
        rid, p, cls, tt, isv, il = ln.rstrip("\n").split("\t")
        tr[rid] = (cls, int(tt), int(isv), int(il))
    return tr
BUCKETS = [(0, 0), (1, 30), (31, 60), (61, 100), (101, 200), (201, 260), (261, 301)]
def bucket(il):
    for i, (lo, hi) in enumerate(BUCKETS):
        if lo <= il <= hi:
            return i
    return len(BUCKETS) - 1
def blabel(i):
    lo, hi = BUCKETS[i]
    return f"{lo}-{hi}"
percls = collections.defaultdict(lambda: [0,0,0,0,0])
perlen = collections.defaultdict(lambda: [0,0,0,0,0])
perlen_all = collections.defaultdict(lambda: [0,0,0,0,0])
cross = collections.defaultdict(lambda: [0,0,0,0,0])
virus = {}; nonvirus = {}
for pool in ("poolA", "poolB"):
    tr = read_truth(pool)
    for arm in ARMS:
        stat = {}
        with open(_k2p(pool, arm) + "/kraken2_output.txt") as f:
            for ln in f:
                p = ln.split("\t")
                if len(p) < 3:
                    continue
                st, rid, tax = p[0], p[1], int(p[2])
                base = rid.rsplit("/", 1)[0]
                e = stat.setdefault(base, [0, 0, 0])
                e[0] += 1
                if st == "C":
                    e[1] += 1
                    e[2] = tax
        assert len(stat) == len(tr), (pool, arm, len(stat), len(tr))
        v = [0,0,0,0,0]; nv = [0,0,0,0,0]
        for rid, (cls, tt, isv, il) in tr.items():
            if cls == "D04_t3dimer":
                continue
            n, nc, tax = stat[rid]
            bi = bucket(il)
            c = None
            if nc == 0:
                c = 1
            elif tax == tt:
                c = 2
            elif tt in anc_set(tax) or tax in anc_set(tt):
                c = 3
            else:
                c = 4
            r = percls[(pool, arm, cls)]
            r[0] += 1; r[c] += 1
            ra = perlen_all[(pool, arm, bi)]
            ra[0] += 1; ra[c] += 1
            if isv:
                v[0] += 1
                if c: v[c] += 1
                rv = perlen[(pool, arm, bi)]
                rv[0] += 1; rv[c] += 1
                rx = cross[(pool, arm, cls, bi)]
                rx[0] += 1; rx[c] += 1
            else:
                nv[0] += 1
                if c: nv[c] += 1
        virus[(pool, arm)] = v
        nonvirus[(pool, arm)] = nv
def agg(cls_sel):
    out = {}
    for pool in ("poolA", "poolB"):
        for arm in ARMS:
            n = unc = ex = lin = mis = 0
            for (p, a, cls), r in percls.items():
                if p == pool and a == arm and cls_sel(cls):
                    n += r[0]; unc += r[1]; ex += r[2]; lin += r[3]; mis += r[4]
            out[(pool, arm)] = (n, unc, ex, lin, mis)
    return out
overall_agg = agg(lambda c: True)
junk = {}
for pool in ("poolA", "poolB"):
    tr = read_truth(pool)
    for arm in ARMS:
        jn = jc = 0
        with open(_k2p(pool, arm) + "/kraken2_output.txt") as f:
            seen = set()
            for ln in f:
                p = ln.split("\t")
                if len(p) < 3: continue
                base = p[1].rsplit("/", 1)[0]
                if base in seen: continue
                seen.add(base)
                if tr[base][0] == "D04_t3dimer":
                    jn += 1
                    if p[0] == "C": jc += 1
        junk[(pool, arm)] = (jn, jc)
def z(k1, n1, k2, n2):
    if n1 == 0 or n2 == 0: return 0.0
    p = (k1 + k2) / (n1 + n2)
    se = math.sqrt(p * (1 - p) * (1 / n1 + 1 / n2)) if 0 < p < 1 else 0.0
    return (k1 / n1 - k2 / n2) / se if se else 0.0
PAIRS = (("none","x7"),("none","x10"),("x7","x10"),("none","x11"),("x7","x11"),("x10","x11"))
with open(f"{B39}/out/score39_overall.tsv", "w") as o:
    o.write("pool\tarm\tscope\tn\tunclassified\tcorrect_exact\tcorrect_lineage\tmisclassified\t"
            "correct_pct\tmis_pct\tunc_pct\n")
    for pool in ("poolA", "poolB"):
        for arm in ARMS:
            for scope, tab in (("ALL", overall_agg), ("VIRUS", None), ("NONVIRUS", None)):
                if scope == "ALL":
                    n, unc, ex, lin, mis = tab[(pool, arm)]
                elif scope == "VIRUS":
                    v = virus[(pool, arm)]; n, unc, ex, lin, mis = v
                else:
                    v = nonvirus[(pool, arm)]; n, unc, ex, lin, mis = v
                o.write(f"{pool}\t{arm}\t{scope}\t{n}\t{unc}\t{ex}\t{lin}\t{mis}\t"
                        f"{100*(ex+lin)/n:.3f}\t{100*mis/n:.3f}\t{100*unc/n:.3f}\n")
        for arm in ARMS:
            jn, jc = junk[(pool, arm)]
            o.write(f"{pool}\t{arm}\tJUNK_D04\t{jn}\t-\t-\t-\t-\t-\t-\tclassified={jc}\n")
with open(f"{B39}/out/score39_class.tsv", "w") as o:
    o.write("pool\tarm\tclass\tn\tunclassified\tcorrect_exact\tcorrect_lineage\tmisclassified\n")
    for (pool, arm, cls), r in sorted(percls.items()):
        o.write(f"{pool}\t{arm}\t{cls}\t" + "\t".join(map(str, r)) + "\n")
with open(f"{B39}/out/score39_len_virus.tsv", "w") as o:
    o.write("pool\tarm\tins_bucket\tn\tunclassified\tcorrect_exact\tcorrect_lineage\tmisclassified\tcorrect_pct\tmis_pct\tunc_pct\n")
    for (pool, arm, bi), r in sorted(perlen.items()):
        n = r[0]
        o.write(f"{pool}\t{arm}\t{blabel(bi)}\t" + "\t".join(map(str, r)) +
                f"\t{100*(r[2]+r[3])/n:.2f}\t{100*r[4]/n:.2f}\t{100*r[1]/n:.2f}\n")
with open(f"{B39}/out/score39_len_all.tsv", "w") as o:
    o.write("pool\tarm\tins_bucket\tn\tunclassified\tcorrect_exact\tcorrect_lineage\tmisclassified\tcorrect_pct\tmis_pct\tunc_pct\n")
    for (pool, arm, bi), r in sorted(perlen_all.items()):
        n = r[0]
        o.write(f"{pool}\t{arm}\t{blabel(bi)}\t" + "\t".join(map(str, r)) +
                f"\t{100*(r[2]+r[3])/n:.2f}\t{100*r[4]/n:.2f}\t{100*r[1]/n:.2f}\n")
with open(f"{B39}/out/score39_cross_virus.tsv", "w") as o:
    o.write("pool\tarm\tclass\tins_bucket\tn\tunclassified\tcorrect_exact\tcorrect_lineage\tmisclassified\n")
    for (pool, arm, cls, bi), r in sorted(cross.items()):
        o.write(f"{pool}\t{arm}\t{cls}\t{blabel(bi)}\t" + "\t".join(map(str, r)) + "\n")
with open(f"{B39}/out/score39_z.tsv", "w") as o:
    o.write("pool\tscope\tmetric\tpair\tz\n")
    for pool in ("poolA", "poolB"):
        for scope, tab in (("ALL", overall_agg), ("VIRUS", None)):
            for arm1, arm2 in PAIRS:
                if scope == "ALL":
                    a = tab[(pool, arm1)]; b = tab[(pool, arm2)]
                else:
                    a = virus[(pool, arm1)]; b = virus[(pool, arm2)]
                za = z(a[4], a[0], b[4], b[0])
                zu = z(a[1], a[0], b[1], b[0])
                zc = z(a[2] + a[3], a[0], b[2] + b[3], b[0])
                o.write(f"{pool}\t{scope}\tmis\t{arm1}vs{arm2}\t{za:.2f}\n")
                o.write(f"{pool}\t{scope}\tunc\t{arm1}vs{arm2}\t{zu:.2f}\n")
                o.write(f"{pool}\t{scope}\tcorrect\t{arm1}vs{arm2}\t{zc:.2f}\n")
zm = {}
for pool in ("poolA", "poolB"):
    for arm in ARMS:
        zc = collections.Counter()
        tr = read_truth(pool)
        empty = {}
        for R in (1, 2):
            with gzip.open(_trimp(pool, arm, R), "rt") as f:
                while True:
                    h = f.readline()
                    if not h: break
                    seq = f.readline().strip(); f.readline(); f.readline()
                    rid = h[1:].split()[0]
                    empty.setdefault(rid, set()).add(seq == "")
        for rid, e in empty.items():
            if True in e:
                il = tr[rid][3]; isv = tr[rid][2]
                zc[(bucket(il), isv)] += 1
        zm[(pool, arm)] = zc
with open(f"{B39}/out/score39_zeromate.tsv", "w") as o:
    o.write("pool\tarm\tins_bucket\tis_virus\tn_pairs_with_empty_mate\n")
    for (pool, arm), zc in sorted(zm.items()):
        for (bi, isv), n in sorted(zc.items()):
            o.write(f"{pool}\t{arm}\t{blabel(bi)}\t{isv}\t{n}\n")
print("SCORE39_KRAKEN_OK")
for pool in ("poolA", "poolB"):
    for arm in ARMS:
        n, unc, ex, lin, mis = overall_agg[(pool, arm)]
        v = virus[(pool, arm)]
        print(f"{pool} {arm}: ALL n={n} corr={100*(ex+lin)/n:.3f}% mis={100*mis/n:.3f}% unc={100*unc/n:.3f}% | "
              f"VIRUS n={v[0]} corr={100*(v[2]+v[3])/v[0]:.3f}% mis={100*v[4]/v[0]:.3f}% unc={100*v[1]/v[0]:.3f}%")
