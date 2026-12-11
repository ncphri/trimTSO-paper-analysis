
import csv
W="work/ext58"
rows=list(csv.DictReader(open(f"{W}/out/lost58_excess_detail.tsv"),delimiter="\t"))
det=list(csv.DictReader(open(f"{W}/out/lost58_classified_detail.tsv"),delimiter="\t"))
q=[]
for d in det:
    if d["zeroed_adapter_only"]=="0" or d["x10_fate"] in ("gray_20_40","cand_ge40"):
        key=(d["sample"],d["pair_idx"])
        r=[x for x in rows if (x["sample"],x["pair_idx"])==key][0]
        zi=0 if "1" in r["zeroed_mates"] else 1
        zin=(r["in_R1"],r["in_R2"])[zi]; zx=(r["x10_R1"],r["x10_R2"])[zi]
        q.append((f"{d['sample']}_{d['pair_idx']}_{d['readname'].split(':')[-1]}_IN",zin))
        q.append((f"{d['sample']}_{d['pair_idx']}_{d['readname'].split(':')[-1]}_X10",zx))
with open(f"{W}/out/edge58_queries.fa","w") as f:
    for n,s in q: f.write(f">{n}\n{s}\n")
print("QUERIES",len(q))
