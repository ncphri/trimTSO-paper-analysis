#!/usr/bin/env python3
# pairres33.py — ペアレベル「片側以上アダプタ残存」本数（x10/x7）× 型
import gzip, collections
TSOF = "AAGCAGTGGTATCAACGCAGAGTACATGGG"
def rc(s): return s.translate(str.maketrans("ACGT", "TGCA"))[::-1]
TSOR = rc(TSOF)
B = "work/ext33"
truth = {}
for ln in open(f"{B}/poolJ/truth_poolJ.tsv"):
    if ln.startswith("readid"): continue
    f = ln.rstrip("\n").split("\t")
    truth[f[0]] = (f[1], int(f[3]), f[7])
def load(p):
    d = {}
    with gzip.open(p, "rt") as f:
        while True:
            h = f.readline()
            if not h: break
            s = f.readline().strip(); f.readline(); f.readline()
            d[h[1:].split()[0]] = s
    return d
# 残存 = 出力が正解挿入断片と一致しないかつ正解の substring でない（=アダプタ残りを伴う）
# 注: over（substring）は「切れたが深い」なので残存に含めない
for arm in ("x10", "x7"):
    o1 = load(f"{B}/trims/poolJ/SYN_poolJ_{arm}_R1.fastq.gz")
    o2 = load(f"{B}/trims/poolJ/SYN_poolJ_{arm}_R2.fastq.gz")
    res = collections.Counter(); tot = collections.Counter()
    for rid, (typ, par, ins) in truth.items():
        r1 = o1.get(rid); r2 = o2.get(rid)
        e1 = (r1 is not None and (r1 == ins or (ins and r1 in ins)))
        e2 = (r2 is not None and (r2 == rc(ins) or (ins and r2 in rc(ins))))
        tot[typ] += 1
        if not (e1 and e2):
            res[typ] += 1
    print(f"{arm}: " + " ".join(f"{t}={res[t]}/{tot[t]}" for t in sorted(tot)) + f" ALL={sum(res.values())}/{sum(tot.values())}")
