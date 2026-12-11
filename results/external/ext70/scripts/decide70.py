#!/usr/bin/env python3
# decide70.py — end70c 結果からサンプル別・mate 別の配列判定表を作る
# 用法: decide70.py <scan_dir> > decision.tsv
import sys, os, re, json
d = sys.argv[1]
rows = {}
for fn in sorted(os.listdir(d)):
    if not fn.startswith("end70c_") or not fn.endswith(".tsv"): continue
    txt = open(os.path.join(d, fn)).read()
    m = re.search(r"label=(\S+) file=(\S+) n=(\d+)", txt)
    label, path, n = m.group(1), m.group(2), int(m.group(3))
    cur = None
    for line in txt.splitlines():
        if line.startswith("#"): continue
        if "\t" in line and not line.startswith(" "):
            cur = line.split("\t")[0]
            rows.setdefault((label, path, cur), {})["n"] = n
        elif line.startswith("  pre5_13="):
            kv = dict((x.split("=")[0].strip(), x.split("=")[1]) for x in line.strip().split("\t"))
            rows[(label, path, cur)].update({k: int(v) for k, v in kv.items()})
        elif line.startswith("  pre5_hist="):
            rows[(label, path, cur)]["pre5_hist"] = line.split("=",1)[1]
        elif line.startswith("  suf5_hist="):
            rows[(label, path, cur)]["suf5_hist"] = line.split("=",1)[1]
        elif line.startswith("  pre3_hist="):
            rows[(label, path, cur)]["pre3_hist"] = line.split("=",1)[1]
        elif line.startswith("  suf3_hist="):
            rows[(label, path, cur)]["suf3_hist"] = line.split("=",1)[1]

FAMS = {"our": ["ourTSOF", "ourTSOR"], "NEB": ["paperSSP", "paperSSPrc"], "RLB": ["paperRLBtso", "paperRLBtsorc"]}
samples = sorted(set(k[0] for k in rows))
print("sample\tmate_file\tfamily\tend13_total\tpre5_13\tsuf5_13\tpre3_13\tsuf3_13\tn_any13\tn_reads")
for s in samples:
    files = sorted(set(k[1] for k in rows if k[0] == s))
    for f in files:
        n = rows[(s, f, "ourTSOF")]["n"]
        for fam, mem in FAMS.items():
            agg = dict(pre5=0, suf5=0, pre3=0, suf3=0, any=0)
            for mname in mem:
                r = rows[(s, f, mname)]
                agg["pre5"] += r["pre5_13"]; agg["suf5"] += r["suf5_13"]
                agg["pre3"] += r["pre3_13"]; agg["suf3"] += r["suf3_13"]
                agg["any"] += r["n_any13"]
            end = agg["pre5"] + agg["suf5"] + agg["pre3"] + agg["suf3"]
            print(f"{s}\t{os.path.basename(f)}\t{fam}\t{end}\t{agg['pre5']}\t{agg['suf5']}\t{agg['pre3']}\t{agg['suf3']}\t{agg['any']}\t{n}")
# サンプル別判定
print("#" * 10)
print("sample\tverdict")
for s in samples:
    files = sorted(set(k[1] for k in rows if k[0] == s))
    fam_end = {f: 0 for f in FAMS}; fam_any = {f: 0 for f in FAMS}
    for fn in files:
        n = rows[(s, fn, "ourTSOF")]["n"]
        for fam, mem in FAMS.items():
            for mname in mem:
                r = rows[(s, fn, mname)]
                fam_end[fam] += r["pre5_13"] + r["suf5_13"] + r["pre3_13"] + r["suf3_13"]
                fam_any[fam] += r["n_any13"]
    best = max(FAMS, key=lambda f: (fam_end[f], fam_any[f]))
    top_any = max(fam_any.values()) or 0
    top_end = max(fam_end.values()) or 0
    nonzero = [f for f in FAMS if fam_end[f] > 0 or fam_any[f] > max(100, 0.05 * max(top_any, top_end, 1))]
    if not nonzero:
        verdict = "no-TSO-detected"
    elif len(nonzero) > 1:
        verdict = "mixed:" + "+".join(sorted(nonzero))
    else:
        verdict = nonzero[0]
    print(f"{s}\t{verdict}\tend13=" + ";".join(f"{f}:{fam_end[f]}" for f in FAMS) + "\tany13=" + ";".join(f"{f}:{fam_any[f]}" for f in FAMS))
