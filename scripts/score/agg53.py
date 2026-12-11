#!/usr/bin/env python3
# agg53.py — posclass53_counts.tsv → 型別集計表（group × arm × 型）＋ 実データ型別割合
# 読み取り: work/ext53/out/posclass53_counts.tsv ＋ ext24/out/posclass24_counts.tsv（突合）
# 書き込み: work/ext53/out/types53_table.tsv・types53_share_vs_x10_11378.tsv 等
import collections
OUT = "work/ext53/out"
COLS = ["at_5p","near5p_junk","at_3p","internal:next_TSO","internal:adapter_prefix",
        "internal:genome","internal:diverged_mid","internal:polyA","internal:other"]
SUBS = ["p5_full","p5_suf","p5_prediv","p3_full","p3_suf","p3_pre","p3_sufdiv"]
TYPE_OF = {"p5_prediv":"A_p5_prediv","p5_suf":"B_p5_suf","p5_full":"D5_full(p5_full)",
           "p3_suf":"C_suf(p3_suf)","p3_pre":"C_pre(p3_pre)","p3_sufdiv":"C_sufdiv(p3_sufdiv)",
           "p3_full":"D3_full(p3_full)"}
TYPES = ["A_p5_prediv","B_p5_suf","D5_full(p5_full)","C_suf(p3_suf)","C_pre(p3_pre)",
         "C_sufdiv(p3_sufdiv)","D3_full(p3_full)"]
agg = collections.defaultdict(collections.Counter)   # (group,arm) -> Counter
per_sample = collections.defaultdict(collections.Counter)
with open(f"{OUT}/posclass53_counts.tsv") as f:
    f.write if False else None
rows = [l.rstrip("\n").split("\t") for l in open(f"{OUT}/posclass53_counts.tsv")]
for r in rows:
    g,S,arm,mate = r[0],r[1],r[2],r[3]
    ntot,nres = int(r[4]),int(r[5])
    cats = dict(zip(COLS, map(int, r[6:6+len(COLS)])))
    subs = dict(zip(SUBS, map(int, r[6+len(COLS):6+len(COLS)+len(SUBS)])))
    f30 = int(r[-1])
    k = (g,arm)
    agg[k]["n_total"] += ntot; agg[k]["n_res13"] += nres; agg[k]["full30int"] += f30
    for c,v in cats.items(): agg[k][c] += v
    for s,v in subs.items(): agg[k][s] += v
    ps = (S if g=="orig" else "setB:"+S, arm)
    per_sample[ps].update({"n_total":ntot,"n_res13":nres,"full30int":f30})
    for s,v in subs.items(): per_sample[ps][s] += v

# ---- 表1: group × arm 型別集計 ----
with open(f"{OUT}/types53_table.tsv","w") as f:
    f.write("group\tarm\tn_total_reads\tn_res13\tres13_pct\t" +
            "\t".join(f"{t}_n\t{t}_pct_res13\t{t}_ppm_total" for t in TYPES) +
            "\tfull30int_n\tfull30int_ppm\tnear5p_junk\tinternal_other\tat_5p\tat_3p\n")
    for (g,arm) in sorted(agg):
        c = agg[(g,arm)]
        nt, nr = c["n_total"], max(c["n_res13"],1)
        cells = []
        for t in TYPES:
            key = [k for k,v in TYPE_OF.items() if v==t][0]
            n = c[key]
            cells.append(f"{n}\t{100.0*n/nr:.3f}\t{1000000.0*n/c['n_total']:.1f}")
        f.write("\t".join(map(str,[g,arm,c["n_total"],c["n_res13"],100.0*c["n_res13"]/c["n_total"]])) +
                "\t" + "\t".join(cells) +
                f"\t{c['full30int']}\t{1000000.0*c['full30int']/c['n_total']:.1f}"
                f"\t{c['near5p_junk']}\t{c['internal:other']}\t{c['at_5p']}\t{c['at_3p']}\n")
print(open(f"{OUT}/types53_table.tsv").read())

# ---- 表2: 実データ型別割合（none アーム＝ 実データに含まれる型の母集団）----
none_all = collections.Counter()
for g in ("orig","setB"):
    none_all.update(agg[(g,"none")])
tot_reads = none_all["n_total"]
with open(f"{OUT}/types53_prevalence_none.tsv","w") as f:
    f.write("type\tn_reads_none_arm\tpct_of_all_reads\tper_million_reads\tpct_of_res13\n")
    for t in TYPES:
        key = [k for k,v in TYPE_OF.items() if v==t][0]
        n = none_all[key]
        f.write(f"{t}\t{n}\t{100.0*n/tot_reads:.5f}\t{1000000.0*n/tot_reads:.1f}\t{100.0*n/none_all['n_res13']:.3f}\n")
    f.write(f"TOTAL_reads\t{tot_reads}\t\t\t\nres13_reads\t{none_all['n_res13']}\t{100.0*none_all['n_res13']/tot_reads:.3f}\t\t\n")
print(open(f"{OUT}/types53_prevalence_none.tsv").read())

# ---- 突合: orig × (redacted,x10) を ext24 posclass24_counts.tsv と照合 ----
ref = collections.defaultdict(collections.Counter)
for l in open("work/ext24/out/posclass24_counts.tsv"):
    p = l.rstrip("\n").split("\t")
    if p[0] == "sample": continue
    S,arm,mate = p[0],p[1],p[2]
    if arm not in ("redacted","x10"): continue
    subs = dict(zip(SUBS, map(int, p[10:10+len(SUBS)])))
    k = ("orig",arm)
    for s,v in subs.items(): ref[k][s] += v
    ref[k]["n_res13"] += int(p[5])
ok = 0; bad = []
for arm in ("redacted","x10"):
    for s in SUBS:
        a, b = agg[("orig",arm)][s], ref[("orig",arm)][s]
        if a == b: ok += 1
        else: bad.append((arm,s,a,b))
    a, b = agg[("orig",arm)]["n_res13"], ref[("orig",arm)]["n_res13"]
    (bad.append(("res13",arm,a,b)) if a!=b else None)
print(f"CROSSCHECK vs posclass24 (orig redacted/x10): ok={ok} mismatch={bad}")
with open(f"{OUT}/crosscheck_posclass24.txt","w") as f:
    f.write(f"ok={ok} mismatch={bad}\n")
print("AGG53_DONE")
