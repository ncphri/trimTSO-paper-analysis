#!/usr/bin/env python3
# fixcheck53.py — (a) posclass24 突合の列番号修正 (b) 16,378 除去の内訳（absent vs 断片除去）
import collections
SUBS = ["p5_full","p5_suf","p5_prediv","p3_full","p3_suf","p3_pre","p3_sufdiv"]
ref = collections.defaultdict(collections.Counter)
for l in open("work/ext24/out/posclass24_counts.tsv"):
    p = l.rstrip("\n").split("\t")
    if p[0] == "sample": continue
    S,arm,mate = p[0],p[1],p[2]
    if arm not in ("redacted","x10"): continue
    for s,v in zip(SUBS, map(int, p[14:21])): ref[("orig",arm)][s] += v
    ref[("orig",arm)]["n_res13"] += int(p[5])
mine = collections.defaultdict(collections.Counter)
for l in open("work/ext53/out/posclass53_counts.tsv"):
    r = l.rstrip("\n").split("\t")
    if r[0] != "orig" or r[2] not in ("redacted","x10"): continue
    for s,v in zip(SUBS, map(int, r[15:22])): mine[("orig",r[2])][s] += v
    mine[("orig",r[2])]["n_res13"] += int(r[5])
ok=0; bad=[]
for arm in ("redacted","x10"):
    for s in SUBS+["n_res13"]:
        a,b = mine[(arm,s)], ref[(arm,s)]
        if a==b: ok+=1
        else: bad.append((arm,s,a,b))
print("CROSSCHECK24:", "ok=",ok, "mismatch=",bad)
open("work/ext53/out/crosscheck_posclass24.txt","w").write("CROSSCHECK vs ext24 posclass24 (orig redacted/x10・16 値):\nok=%d/16 mismatch=%s\n" % (ok,bad))

stat = collections.defaultdict(collections.Counter)
for l in open("work/ext53/out/resid16378_detail.tsv"):
    p = l.rstrip("\n").split("\t")
    if p[0]=="sample": continue
    typ = p[3]; stat[typ]["n"]+=1; stat["TOTAL"]["n"]+=1
    if p[9]=="0": stat[typ]["absent_M"]+=1; stat["TOTAL"]["absent_M"]+=1
    elif p[10]=="no": stat[typ]["frag_removed_M"]+=1; stat["TOTAL"]["frag_removed_M"]+=1
    else: stat[typ]["frag_kept_M"]+=1; stat["TOTAL"]["frag_kept_M"]+=1
    if p[11]=="0": stat[typ]["absent_E"]+=1; stat["TOTAL"]["absent_E"]+=1
    elif p[12]=="no": stat[typ]["frag_removed_E"]+=1; stat["TOTAL"]["frag_removed_E"]+=1
    if p[13]=="0": stat[typ]["absent_L"]+=1; stat["TOTAL"]["absent_L"]+=1
    elif p[14]=="no": stat[typ]["frag_removed_L"]+=1; stat["TOTAL"]["frag_removed_L"]+=1
cols = ["n","absent_M","frag_removed_M","frag_kept_M","absent_E","frag_removed_E","absent_L","frag_removed_L"]
with open("work/ext53/out/resid16378_removed_breakdown.tsv","w") as f:
    f.write("type\t" + "\t".join(cols) + "\n")
    for t in sorted(stat):
        f.write(t + "\t" + "\t".join(str(stat[t][c]) for c in cols) + "\n")
print(open("work/ext53/out/resid16378_removed_breakdown.tsv").read())
print("FIXCHECK53_DONE")
