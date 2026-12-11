#!/usr/bin/env python3
# score33.py — ext33 §3: 正解ベース採点（型別 × パラメータ別 × アーム別）
# 判定（リード毎・期待挿入断片 exp = R1: ins / R2: rc(ins) との文字列一致で機械判定）:
#   exact   = 出力 == exp（正しく切れた・位置ズレなし）
#   over    = 出力 ⊂ exp（切りすぎ・loss bp = len(exp)-len(out)・位置 tag: pre/suf/inner）
#   under   = exp ⊂ 出力（残存アダプタ断片あり・resid = 出力から exp を除いた前後文字列）
#   empty   = 出力 0bp / discarded = -s に追放 / gone = 出力に readid 無し（ペア消失）
#   other   = 上記どれでもない（例を監査ファイルへ）
# 用法: score33.py <POOL>
import gzip, sys, os, collections
B = "work/ext33"
POOL = sys.argv[1] if len(sys.argv) > 1 else "poolJ"
D = f"{B}/trims/{POOL}"
ARMS = ("none", "x7", "x10")
def rc(s):
    return s.translate(str.maketrans("ACGT", "TGCA"))[::-1]
truth = {}
for ln in open(f"{B}/{POOL}/truth_{POOL}.tsv"):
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
TYPES = sorted({t for t, _, _, _, _ in truth.values()})
PNAME = {t: pn for t, pn, _, _, _ in truth.values()}
VKEYS = ("exact", "over", "under", "empty", "discarded", "gone", "other")
cntP = collections.defaultdict(lambda: collections.Counter())      # (arm,type,param,mate)->Counter
overbp = collections.defaultdict(int)                              # (arm,type,param)->bp
ovpos = collections.defaultdict(collections.Counter)               # (arm,type,param)->pre/suf/inner
resid = collections.defaultdict(collections.Counter)               # (arm,type)->resid string Counter
othex = open(f"{B}/score33_{POOL}_other_examples.txt", "w")
pair_ex = collections.Counter()                                    # (arm,type)->both-mate exact
pair_n = collections.Counter()
for arm in ARMS:
    o1 = load_fq(f"{D}/SYN_{POOL}_{arm}_R1.fastq.gz")
    o2 = load_fq(f"{D}/SYN_{POOL}_{arm}_R2.fastq.gz")
    assert o1 is not None and o2 is not None, f"missing output for {arm}"
    ts = None
    tsp = f"{D}/SYN_{POOL}_{arm}_ts.fastq.gz"
    if os.path.exists(tsp):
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
            if mate == 2:
                pair_n[(arm, typ)] += 1
                if cntP[(arm, typ, par, 1)]["exact"] and cntP[(arm, typ, par, 2)]["exact"]:
                    pass
    # pair-level exact: 再計算（同一 param の両 mate exact の数）は per-param で
    othex.flush()
    print(f"SCORED {arm}", flush=True)
# pair exact: param 単位で min(両 mate exact)は正確でないので、別途 mate ペア単位で再集計
# → 簡略化: per-param で mate1 exact かつ mate2 exact のリード数を先に数え直した方が正確だが、
#   生成時に同一 rid の両 mate が決定的なので pair_exact = #(rid: 両 mate exact) として再走
pair_exact = collections.Counter()
for arm in ARMS:
    o1 = load_fq(f"{D}/SYN_{POOL}_{arm}_R1.fastq.gz")
    o2 = load_fq(f"{D}/SYN_{POOL}_{arm}_R2.fastq.gz")
    for rid, (typ, pname, par, ins, il) in truth.items():
        if o1.get(rid) == ins and o2.get(rid) == rc(ins):
            pair_exact[(arm, typ)] += 1
    del o1, o2
# per-param TSV
w = open(f"{B}/score33_{POOL}_params.tsv", "w")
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
# per-type TSV（両 mate 合算）
w = open(f"{B}/score33_{POOL}_types.tsv", "w")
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
# overall
w = open(f"{B}/score33_{POOL}_overall.tsv", "w")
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
# 残存文字列監査（under リードの残 TSO 部分・型別 top20）
w = open(f"{B}/score33_{POOL}_resid.tsv", "w")
w.write("arm\ttype\tresid(pre|suf)\tn\n")
for (arm, typ), c in sorted(resid.items()):
    for s, n in c.most_common(20):
        w.write(f"{arm}\t{typ}\t{s}\t{n}\n")
w.close()
othex.close()
print("SCORE33_DONE", flush=True)
