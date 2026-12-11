#!/usr/bin/env python3
# xcheck72.py — dec_*.tsv の res13% が 70/71 既存 verbatim 採点と全一致か突合
import glob, os, sys

def load(path):
    d = {}
    for line in open(path):
        if line.startswith("#") or line.startswith("sample\t") or line.startswith("LOST") or not line.strip():
            continue
        p = line.rstrip("\n").split("\t")
        if len(p) < 6: continue
        d[(p[0], p[1], p[2])] = p[5]
    return d

W70 = "work/ext70/score"; W71 = "work/ext71/score"; W72 = "work/ext72/score"
W70I = "work/ext70/intern/score"
# 対応: dec_our_{S} <-> eb1129_our_{S}.tsv / eb71129_our_{S}_new / eb71129_our_{S}_sub1m_new 等
def candidates(tag, s):
    out = []
    if tag == "our":
        for base in (W70, W71, W70I):
            for pat in (f"eb1129_our_{s}.tsv", f"eb71129_our_{s}_new.tsv", f"eb71129_our_{s}_sub1m_new.tsv", f"ebOUR_{s}.tsv"):
                p = os.path.join(base, pat)
                if os.path.exists(p): out.append(p)
    else:
        for base in (W70, W71, W70I):
            for pat in (f"eb1129_RLB_{s}.tsv", f"eb71129_RLB_{s}_new.tsv", f"eb71129_RLB_{s}_sub1m_new.tsv", f"ebRLB_{s}.tsv"):
                p = os.path.join(base, pat)
                if os.path.exists(p): out.append(p)
    return out

n_match = n_mismatch = n_noref = 0
mism = []
for tag, fam in (("our", "dec_our"), ("RLB", "dec_RLB")):
    for f in sorted(glob.glob(os.path.join(W72, fam + "_*.tsv"))):
        s = os.path.basename(f)[len(fam)+1:-4]
        dec = load(f)
        refs = {}
        for rf in candidates(tag, s):
            refs.update(load(rf))
        for k, v in dec.items():
            if k in refs:
                if v == refs[k]: n_match += 1
                else:
                    n_mismatch += 1; mism.append((tag, s, k, v, refs[k]))
            else:
                n_noref += 1
print(f"match={n_match} mismatch={n_mismatch} no_ref={n_noref}")
for m in mism[:20]: print("MISMATCH", m)
# no_ref の内訳（new arm だけなら期待通り）
from collections import Counter
c = Counter()
for tag, fam in (("our", "dec_our"), ("RLB", "dec_RLB")):
    for f in sorted(glob.glob(os.path.join(W72, fam + "_*.tsv"))):
        s = os.path.basename(f)[len(fam)+1:-4]
        dec = load(f)
        refs = {}
        for rf in candidates(tag, s):
            refs.update(load(rf))
        for k, v in dec.items():
            if k not in refs: c[(s, k[1])] += 1
for k, v in sorted(c.items()): print("NO_REF", k, v)
