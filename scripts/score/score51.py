#!/usr/bin/env python3
# score51.py — ext51 §1: 新採点基準（完全正解＋判別不能 統合カテゴリ）による正解ベース採点
# 旧基準（score33 準拠）: exact / over / under / empty / discarded / gone / other
# 新基準: over リードのうち「食べられた塩基が、結合部のアダプタ継続配列と完全一致
#   （＝文字列上、正しい切り位置と区別不能＝microhomology 判別不能）」ものを
#   over_indist（判別不能）として「完全正解＋判別不能」統合カテゴリ combined に集計。
#   非一致の over のみ over_dist（真の過切）として計上。この基準は全アーム（redacted/trimTSO/x10/x11/cutadapt 側）
#   へ同一適用（コメント 2026-12-08 §4）。
# 判別不能規則（R1 視点に正規化＝mate2 は rc してから ins と比較・bdecomp42 と同一流儀）:
#   5' 側 over（front 消費）: 消費列 == 断片終端からのアダプタ継続 cont5 の先頭一致
#     A_p5_prediv(k): cont5 = TSOF[k:30] / B_p5_suf: cont5 = TSOF[25:30]="ATGGG"
#     D5_P25: "ATGGG" / D5_full: ""（継続なし＝判別不能なし）
#   3' 側 over（tail 消費）: 消費列 == 断片始端より前側のアダプタ直前列 pre3 の末尾一致
#     C_suf_p3(a0): pre3 = TSOR[:a0] / C_pre_p3(j): pre3 = TSOR[:5] / D3_P25R: pre3 = TSOR[:5] / D3_full: ""
#     A/B/D5 型: pre3=""、C/D3 型: cont5=""
#   inner 消費（両側）: 両側とも判別不能のときのみ over_indist
# 用法: score51.py <POOL> <TRUTH> <OUTPREFIX> arm:TRIMDIR ...
#   （出力 = OUTPREFIX_types.tsv / _overall.tsv / _pair.tsv、none/各 arm の出力は
#    TRIMDIR/SYN_<POOL>_<arm>_R{1,2}.fastq.gz [+ 同名 _ts.fastq.gz があれば discarded 判定]）
import gzip, sys, collections
TSOF = "AAGCAGTGGTATCAACGCAGAGTACATGGG"
def rc(s): return s.translate(str.maketrans("ACGT", "TGCA"))[::-1]
TSOR = rc(TSOF)
def junctions(typ, par):
    if typ == "A_p5_prediv": return TSOF[par:30], ""
    if typ == "B_p5_suf":    return TSOF[25:30], ""
    if typ == "D5_P25":      return TSOF[25:30], ""
    if typ == "D5_full":     return "", ""
    if typ == "C_suf_p3":    return "", TSOR[:par]
    if typ == "C_pre_p3":    return "", TSOR[:5]
    if typ == "D3_P25R":     return "", TSOR[:5]
    if typ == "D3_full":     return "", ""
    raise ValueError(typ)
POOL, TRUTH, OUTP = sys.argv[1], sys.argv[2], sys.argv[3]
ARMS = [a.split(":", 1) for a in sys.argv[4:]]
truth = {}
for ln in open(TRUTH):
    if ln.startswith("readid"): continue
    rid, typ, pname, par, tax, isv, il, ins = ln.rstrip("\n").split("\t")
    truth[rid] = (typ, pname, int(par), ins, int(il))
print(f"truth n={len(truth)}", flush=True)
def load_fq(path):
    d = {}
    if not __import__("os").path.exists(path): return None
    with gzip.open(path, "rt") as f:
        while True:
            h = f.readline()
            if not h: break
            s = f.readline().strip(); f.readline(); f.readline()
            d[h[1:].split()[0].rsplit("/", 1)[0]] = s
    return d
TYPES = sorted({t for t, _, _, _, _ in truth.values()})
PNAME = {t: pn for t, pn, _, _, _ in truth.values()}
VKEYS = ("exact", "over_indist", "over_dist", "under", "empty", "discarded", "gone", "other")
cnt = collections.defaultdict(collections.Counter)       # (arm,type)->Counter
ovbp = collections.defaultdict(int)                      # (arm,type)->bp (over 計)
micro_eaten = collections.defaultdict(collections.Counter)  # (arm,type)->eaten str
def verdict(arm, typ, par, mate, s, exp, othex):
    cont5, pre3 = junctions(typ, par)
    if s == exp: return "exact", 0
    if exp == "":
        return "under", 0
    if s == "": return "empty", len(exp)
    if s in exp:
        i = exp.find(s)
        front = exp[:i]; tail = exp[i + len(s):]
        ind = (cont5.startswith(front)
               and len(tail) <= len(pre3) and pre3.endswith(tail))
        k = len(front) + len(tail)
        if ind: micro_eaten[(arm, typ)][front + "|" + tail] += 1
        return ("over_indist" if ind else "over_dist"), k
    if exp in s: return "under", 0
    othex.write(f"OTHER {arm} {typ} mate={mate} exp={exp} out={s}\n")
    return "other", 0
pair_exact = collections.Counter(); pair_comb = collections.Counter(); pair_n = collections.Counter()
othex = open(f"{OUTP}_other_examples.txt", "w")
for arm, D in ARMS:
    o1 = load_fq(f"{D}/SYN_{POOL}_{arm}_R1.fastq.gz")
    o2 = load_fq(f"{D}/SYN_{POOL}_{arm}_R2.fastq.gz")
    assert o1 is not None and o2 is not None, f"missing {arm} output"
    ts = load_fq(f"{D}/SYN_{POOL}_{arm}_ts.fastq.gz")
    for rid, (typ, pname, par, ins, il) in truth.items():
        ok = {}
        for mate, out, exp in ((1, o1, ins), (2, o2, ins)):   # mate2 は出力を rc して R1 視点に正規化 → exp は ins のまま
            if rid in out:
                s = out[rid] if mate == 1 else rc(out[rid])   # R1 視点に正規化
                v, k = verdict(arm, typ, par, mate, s, exp, othex)
                if v.startswith("over"): ovbp[(arm, typ)] += k
                ok[mate] = v
            elif ts is not None and rid in ts:
                ok[mate] = "discarded"
            else:
                ok[mate] = "gone"
            cnt[(arm, typ)][ok[mate]] += 1
        pair_n[(arm, typ)] += 1
        if ok[1] == "exact" and ok[2] == "exact": pair_exact[(arm, typ)] += 1
        if ok[1] in ("exact", "over_indist") and ok[2] in ("exact", "over_indist"):
            pair_comb[(arm, typ)] += 1
    print(f"SCORED {arm}", flush=True)
    del o1, o2, ts
othex.close()
w = open(f"{OUTP}_types.tsv", "w")
w.write("arm\ttype\tpname\tn_reads\t" + "\t".join(VKEYS)
        + "\told_exact%\tnew_combined%\tdelta_pp\tover_bp_total\tunder%\tpair_exact\tpair_comb\tpair_n\tPairExact%\tPairComb%\n")
for arm, _ in ARMS:
    for typ in TYPES:
        c = cnt[(arm, typ)]; n = sum(c[v] for v in VKEYS)
        comb = c["exact"] + c["over_indist"]
        pe, pc = pair_exact[(arm, typ)], pair_comb[(arm, typ)]
        w.write(f"{arm}\t{typ}\t{PNAME[typ]}\t{n}\t" + "\t".join(str(c[v]) for v in VKEYS)
                + f"\t{100*c['exact']/n if n else 0:.2f}\t{100*comb/n if n else 0:.2f}"
                + f"\t{100*(comb-c['exact'])/n if n else 0:+.2f}\t{ovbp[(arm,typ)]}"
                + f"\t{100*c['under']/n if n else 0:.2f}\t{pe}\t{pc}\t{pair_n[(arm,typ)]}"
                + f"\t{100*pe/pair_n[(arm,typ)] if pair_n[(arm,typ)] else 0:.2f}"
                + f"\t{100*pc/pair_n[(arm,typ)] if pair_n[(arm,typ)] else 0:.2f}\n")
w.close()
w = open(f"{OUTP}_overall.tsv", "w")
w.write("arm\tn_reads\t" + "\t".join(VKEYS) + "\told_exact%\tnew_combined%\tdelta_pp\tover_bp_total\n")
for arm, _ in ARMS:
    agg = collections.Counter()
    for (a, t), c in cnt.items():
        if a == arm: agg.update(c)
    n = sum(agg[v] for v in VKEYS)
    w.write(f"{arm}\t{n}\t" + "\t".join(str(agg[v]) for v in VKEYS)
            + f"\t{100*agg['exact']/n if n else 0:.2f}\t{100*(agg['exact']+agg['over_indist'])/n if n else 0:.2f}"
            + f"\t{100*agg['over_indist']/n if n else 0:+.2f}"
            + f"\t{sum(bp for (a,t),bp in ovbp.items() if a==arm)}\n")
w.close()
w = open(f"{OUTP}_micro_eaten.tsv", "w")
w.write("arm\ttype\teaten(front|tail)\tn\n")
for (arm, typ), c in sorted(micro_eaten.items()):
    for s, n in c.most_common(10):
        w.write(f"{arm}\t{typ}\t{s}\t{n}\n")
w.close()
print("SCORE51_DONE", flush=True)
