#!/usr/bin/env python3
# bdecomp42.py — ext42 §2: poolJ B 型（B_p5_suf・TSOF[a0:25]+ゲノム）の redacted/x10/x11 出力分解
# 読み取りのみ: work/ext33（truth・redacted・x10 出力）work/ext38（x11 出力）
# 書き込み: work/ext42/
import gzip, collections, json

TSOF = "AAGCAGTGGTATCAACGCAGAGTACATGGG"
TAIL = TSOF[25:]            # "ATGGG" = 30mer アダプタの断片継続側
B33 = "work/ext33"
OUT = "work/ext42"
def rc(s): return s.translate(str.maketrans("ACGT", "TGCA"))[::-1]

truth = {}
for ln in open(f"{B33}/poolJ/truth_poolJ.tsv"):
    if ln.startswith("readid"): continue
    rid, typ, pname, par, tax, isv, il, ins = ln.rstrip("\n").split("\t")
    if typ == "B_p5_suf":
        truth[rid] = (int(par), ins)
print(f"truth B rows={len(truth)}", flush=True)

def load_fq(path):
    d = {}
    with gzip.open(path, "rt") as f:
        while True:
            h = f.readline()
            if not h: break
            s = f.readline().strip(); f.readline(); f.readline()
            d[h[1:].split()[0].rsplit("/", 1)[0]] = s
    return d

ENG = {
    "redacted":   B33 + "/trims/poolJ/SYN_poolJ_redacted_R{}.fastq.gz",
    "x10": B33 + "/trims/poolJ/SYN_poolJ_x10_R{}.fastq.gz",
    "x11": "work/ext38/trims/poolJ/SYN_poolJ_x11_R{}.fastq.gz",
}

# 予測モデル（E -p スコア則）: 真候補 x0=25-a0 (score=x0, cost0) に対し、
# insert 側へ k bp 延長候補 score = x0+k-4*hamming(ins[:k], TAIL[:k])。最勝 k = max k>4*mm。
def predict_over_k(ins):
    best = 0
    for k in range(1, min(len(TAIL), len(ins)) + 1):
        mm = sum(1 for q in range(k) if ins[q] != TAIL[q])
        if k > 4 * mm:
            best = k
    return best

rows = []                      # (engine, a0, view, verdict, k, microhom, first_base)
resid_cnt = collections.defaultdict(collections.Counter)   # (engine,view)->resid
eaten_cnt = collections.defaultdict(collections.Counter)   # (engine,view)->eaten
pred_agree = collections.Counter()                          # (engine,pred,obs)
pred_model = collections.Counter()                          # (engine,predk)->n
firstbase = collections.defaultdict(lambda: collections.Counter())  # (engine,firstbase)->verdict
for eng, pat in ENG.items():
    o1 = load_fq(pat.format(1)); o2 = load_fq(pat.format(2))
    for rid, (a0, ins) in truth.items():
        for view, table in (("R1", o1), ("R2", o2)):
            if rid not in table:
                v = "gone"; k = 0; eaten = ""; micro = ""
            else:
                s = table[rid] if view == "R1" else rc(table[rid])  # R2 は R1 視点に正規化
                if s == ins:
                    v = "exact"; k = 0; eaten = ""; micro = ""
                elif s == "":
                    v = "empty"; k = len(ins); eaten = ins; micro = ""
                elif ins.endswith(s) and s:
                    k = len(ins) - len(s); eaten = ins[:k]; v = "over"
                    micro = "micro_exact" if eaten == TAIL[:k] else "other"
                elif s.endswith(ins) and len(s) > len(ins):
                    k = len(s) - len(ins); eaten = ""; v = "under"
                    resid_cnt[(eng, view)][s[:len(s) - len(ins)]] += 1
                    micro = ""
                elif s in ins:
                    k = len(ins) - len(s); eaten = ins[:k]; v = "over_inner"; micro = "other"
                else:
                    v = "other"; k = 0; eaten = ""; micro = ""
            rows.append((eng, a0, view, v, k, micro, ins[0] if ins else ""))
            if v in ("over", "over_inner") or (v == "empty" and False):
                eaten_cnt[(eng, view)][eaten] += 1
            if ins:
                firstbase[(eng, ins[0])][v] += 1
    # redacted の予測モデル照合（redacted のみ・over 判定済み行で）
    if eng == "redacted":
        for rid, (a0, ins) in truth.items():
            pk = predict_over_k(ins)
            pred_model[pk] += 1
            for view, table in (("R1", o1), ("R2", o2)):
                s = table.get(rid)
                if s is None: continue
                s = s if view == "R1" else rc(s)
                ok = (len(ins) - len(s)) if (s and ins.endswith(s)) else (-1 if s != ins else 0)
                pred_agree[(pk, ok)] += 1

# 出力
with open(f"{OUT}/btype_decomp.tsv", "w") as f:
    f.write("engine\ta0\tfrag_len\tn_views\texact\tover\tover_bp\tunder\tempty\tother\tgone\t"
            "exact%\tover%\tunder%\tover_micro_exact\tover_other\tmean_over_bp\n")
    agg = collections.defaultdict(lambda: collections.Counter())
    for eng, a0, view, v, k, micro, fb in rows:
        key = (eng, a0)
        agg[key]["n"] += 1
        agg[key][v] += 1
        if v.startswith("over"):
            agg[key]["over_bp"] += k
            agg[key]["micro_" + micro] += 1
    for (eng, a0) in sorted(agg):
        c = agg[(eng, a0)]; n = c["n"]; ov = c["over"] + c["over_inner"]
        f.write(f"{eng}\t{a0}\t{25-a0}\t{n}\t{c['exact']}\t{ov}\t{c['over_bp']}\t{c['under']}\t"
                f"{c['empty']}\t{c['other']}\t{c['gone']}\t"
                f"{100.0*c['exact']/n:.2f}\t{100.0*ov/n:.2f}\t{100.0*c['under']/n:.2f}\t"
                f"{c['micro_micro_exact']}\t{c['micro_other']}\t"
                f"{(c['over_bp']/ov if ov else 0):.2f}\n")

# 合計（engine×type 全体・read 両 arm 合算）
with open(f"{OUT}/btype_totals.tsv", "w") as f:
    f.write("engine\tn_views\texact\tover\tover_bp\tunder\tempty\tother\tgone\texact%\tover%\tunder%\tmicro_exact_share\n")
    tot = collections.defaultdict(collections.Counter)
    for eng, a0, view, v, k, micro, fb in rows:
        tot[eng]["n"] += 1; tot[eng][v] += 1
        if v.startswith("over"):
            tot[eng]["over_bp"] += k; tot[eng]["micro_" + micro] += 1
    for eng in ENG:
        c = tot[eng]; n = c["n"]; ov = c["over"] + c["over_inner"]
        f.write(f"{eng}\t{n}\t{c['exact']}\t{ov}\t{c['over_bp']}\t{c['under']}\t{c['empty']}\t"
                f"{c['other']}\t{c['gone']}\t{100.0*c['exact']/n:.2f}\t{100.0*ov/n:.2f}\t"
                f"{100.0*c['under']/n:.2f}\t{(c['micro_micro_exact']/ov if ov else 0):.4f}\n")

# over bp ヒストグラム・eaten 文字列・insert 頭文字相関・under resid・予測モデル
h = collections.defaultdict(collections.Counter)
for eng, a0, view, v, k, micro, fb in rows:
    if v.startswith("over"): h[eng][k] += 1
with open(f"{OUT}/btype_over_bphist.tsv", "w") as f:
    f.write("engine\tover_bp\tn\n")
    for eng in ENG:
        for k in sorted(h[eng]): f.write(f"{eng}\t{k}\t{h[eng][k]}\n")
with open(f"{OUT}/btype_eaten_top.tsv", "w") as f:
    f.write("engine\tview\teaten\tn\n")
    for (eng, view), c in sorted(eaten_cnt.items()):
        for s, n in c.most_common(12): f.write(f"{eng}\t{view}\t{s}\t{n}\n")
with open(f"{OUT}/btype_firstbase.tsv", "w") as f:
    f.write("engine\tfirst_base\tn\texact\tover\tover%\tunder\tother\n")
    for (eng, fb), c in sorted(firstbase.items()):
        n = sum(c.values()); ov = c["over"] + c["over_inner"]
        f.write(f"{eng}\t{fb}\t{n}\t{c['exact']}\t{ov}\t{100.0*ov/n:.2f}\t{c['under']}\t{c['other']+c['empty']+c['gone']}\n")
with open(f"{OUT}/btype_under_resid.tsv", "w") as f:
    f.write("engine\tview\tresid\tn\n")
    for (eng, view), c in sorted(resid_cnt.items()):
        for s, n in c.most_common(30): f.write(f"{eng}\t{view}\t{s}\t{n}\n")
with open(f"{OUT}/btype_predmodel.tsv", "w") as f:
    f.write("pred_k\tn_pred\tagree\tobs_diff\n")
    tot_pred = collections.Counter(); agr = collections.Counter()
    for (pk, ok), n in pred_agree.items():
        tot_pred[pk] += n
        if pk == ok: agr["agree"] += n
        agr["total"] += n
    for pk in sorted(tot_pred): f.write(f"{pk}\t{tot_pred[pk]}\t\t\n")
    f.write(f"AGREE\t{agr['agree']}\t{agr['total']}\t{100.0*agr['agree']/agr['total']:.2f}%\n")
print("DONE", flush=True)
for fn in ("btype_totals.tsv",):
    print(open(f"{OUT}/{fn}").read())
