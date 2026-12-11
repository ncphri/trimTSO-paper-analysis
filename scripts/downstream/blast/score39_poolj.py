#!/usr/bin/env python3
# score39_poolj.py — ext39 §4: poolJ 正解ベース採点（none・redacted・x11・score33.py 流用）
#   none/E = ext33 既存出力（trims/poolJ）、x11 = ext39/trim
# 判定 = score33.py と同一:
#   exact   = 出力 == 正解挿入断片 exp（位置ズレなし）
#   over    = 出力 ⊂ exp（切りすぎ・loss bp 記録）
#   under   = exp ⊂ 出力（残存アダプタ断片あり）
#   empty/discarded/gone/other
import gzip, sys, os, collections
B33 = "work/ext33"
B39 = "work/ext39"
POOL = "poolJ"
ARMS = ("none", "redacted", "x11")
def rc(s):
    return s.translate(str.maketrans("ACGT", "TGCA"))[::-1]
truth = {}
for ln in open(f"{B33}/poolJ/truth_poolJ.tsv"):
    if ln.startswith("readid"):
        continue
    rid, typ, pname, par, tax, isv, il, ins = ln.rstrip("\n").split("\t")
    truth[rid] = (typ, pname, int(par), ins, int(il))
print(f"truth n={len(truth)}", flush=True)
def load_fq(path):
    d = {}
    if not os.path.exists(path):
        return None
    with gzip.open(path, "rt") as f:
        while True:
            h = f.readline()
            if not h:
                break
            s = f.readline().strip(); f.readline(); f.readline()
            rid = h[1:].split()[0].rsplit("/", 1)[0]
            d[rid] = s
    return d
def out_path(arm, R):
    if arm == "x11":
        return f"{B39}/trim/poolJ_x11_R{R}.fastq.gz"
    return f"{B33}/trims/poolJ/SYN_poolJ_{arm}_R{R}.fastq.gz"
TYPES = sorted({t for t, _, _, _, _ in truth.values()})
PNAME = {t: pn for t, pn, _, _, _ in truth.values()}
VKEYS = ("exact", "over", "under", "empty", "discarded", "gone", "other")
cntP = collections.defaultdict(lambda: collections.Counter())
overbp = collections.defaultdict(int)
ovpos = collections.defaultdict(collections.Counter)
resid = collections.defaultdict(collections.Counter)
othex = open(f"{B39}/out/score39_poolJ_other_examples.txt", "w")
for arm in ARMS:
    o1 = load_fq(out_path(arm, 1))
    o2 = load_fq(out_path(arm, 2))
    assert o1 is not None and o2 is not None, f"missing output for {arm}"
    ts = None
    tsp = f"{B33}/trims/poolJ/SYN_poolJ_{arm}_ts.fastq.gz" if arm == "redacted" else None
    if tsp and os.path.exists(tsp):
        ts = load_fq(tsp)
    for rid, (typ, pname, par, ins, il) in truth.items():
        for mate, out, exp in ((1, o1, ins), (2, o2, rc(ins))):
            if rid in out:
                s = out[rid]
                if s == exp:
                    v = "exact"
                elif exp == "":
                    v = "under"; resid[(arm, typ)][s + "|"] += 1
                elif s == "":
                    v = "empty"
                elif s in exp:
                    v = "over"
                    overbp[(arm, typ, par)] += len(exp) - len(s)
                    i = exp.find(s)
                    ovpos[(arm, typ, par)]["pre" if i == 0 else ("suf" if i + len(s) == len(exp) else "inner")] += 1
                elif exp in s:
                    v = "under"
                    i = s.find(exp)
                    resid[(arm, typ)][s[:i] + "|" + s[i + len(exp):]] += 1
                else:
                    v = "other"
                    if cntP[(arm, typ, par, mate)]["other"] < 3:
                        othex.write(f"OTHER {arm} {typ} {pname}={par} mate={mate} rid={rid}\nexp={exp}\nout={s}\n")
            elif ts is not None and rid in ts:
                v = "discarded"
            else:
                v = "gone"
            cntP[(arm, typ, par, mate)][v] += 1
    othex.flush()
    print(f"SCORED {arm}", flush=True)
othex.close()
pair_exact = collections.Counter()
pair_n = collections.Counter()
for arm in ARMS:
    o1 = load_fq(out_path(arm, 1))
    o2 = load_fq(out_path(arm, 2))
    for rid, (typ, pname, par, ins, il) in truth.items():
        pair_n[(arm, typ)] += 1
        if o1.get(rid) == ins and o2.get(rid) == rc(ins):
            pair_exact[(arm, typ)] += 1
    del o1, o2
w = open(f"{B39}/out/score39_poolJ_params.tsv", "w")
w.write("arm\ttype\tpname\tparam\tn\t" + "\t".join(f"{v}_r{m}" for m in (1, 2) for v in VKEYS)
        + "\tover_bp_total\tover_bp_mean\tover_pos_pre\tover_pos_suf\tover_pos_inner\n")
for arm in ARMS:
    for typ in TYPES:
        params = sorted({pp for (a, t, pp, m) in cntP if a == arm and t == typ})
        for par in params:
            c1 = cntP[(arm, typ, par, 1)]; c2 = cntP[(arm, typ, par, 2)]
            pname = PNAME[typ]
            n = sum(c1.values())
            bt = overbp[(arm, typ, par)]
            bo = c1["over"] + c2["over"]
            w.write(f"{arm}\t{typ}\t{pname}\t{par}\t{n}\t"
                    + "\t".join(str(c1[v]) for v in VKEYS) + "\t"
                    + "\t".join(str(c2[v]) for v in VKEYS) + "\t"
                    + f"{bt}\t{(bt/bo if bo else 0):.2f}\t"
                    + f"{ovpos[(arm,typ,par)]['pre']}\t{ovpos[(arm,typ,par)]['suf']}\t{ovpos[(arm,typ,par)]['inner']}\n")
w.close()
w = open(f"{B39}/out/score39_poolJ_types.tsv", "w")
w.write("arm\ttype\tn_reads\t" + "\t".join(VKEYS) + "\tread_exact%\tpair_exact\tpair_n\t PairExact%\tover_bp_total\tunder%\n")
for arm in ARMS:
    for typ in TYPES:
        agg = collections.Counter()
        for (a, t, p, m), c in cntP.items():
            if a == arm and t == typ:
                agg.update(c)
        n = sum(agg[v] for v in VKEYS)
        ex = agg["exact"]
        w.write(f"{arm}\t{typ}\t{n}\t" + "\t".join(str(agg[v]) for v in VKEYS)
                + f"\t{100*ex/n if n else 0:.2f}\t{pair_exact[(arm,typ)]}\t{pair_n[(arm,typ)]}"
                + f"\t{100*pair_exact[(arm,typ)]/pair_n[(arm,typ)] if pair_n[(arm,typ)] else 0:.2f}"
                + f"\t{sum(bp for (a,t,p),bp in overbp.items() if a==arm and t==typ)}"
                + f"\t{100*agg['under']/n if n else 0:.2f}\n")
w.close()
w = open(f"{B39}/out/score39_poolJ_overall.tsv", "w")
w.write("arm\tn_reads\t" + "\t".join(VKEYS) + "\tread_exact%\tover_bp_total\n")
for arm in ARMS:
    agg = collections.Counter()
    for (a, t, p, m), c in cntP.items():
        if a == arm:
            agg.update(c)
    n = sum(agg[v] for v in VKEYS)
    w.write(f"{arm}\t{n}\t" + "\t".join(str(agg[v]) for v in VKEYS)
            + f"\t{100*agg['exact']/n if n else 0:.2f}\t{sum(bp for (a,t,p),bp in overbp.items() if a==arm)}\n")
w.close()
w = open(f"{B39}/out/score39_poolJ_resid.tsv", "w")
w.write("arm\ttype\tresid(pre|suf)\tn\n")
for (arm, typ), c in sorted(resid.items()):
    for s, n in c.most_common(20):
        w.write(f"{arm}\t{typ}\t{s}\t{n}\n")
w.close()
print("SCORE39_POOLJ_DONE", flush=True)
