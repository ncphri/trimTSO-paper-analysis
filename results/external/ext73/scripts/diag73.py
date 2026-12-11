#!/usr/bin/env python3
# diag73.py — noTSO（13bp 痕跡なし）リードの変化・dropout を 10-12bp RLB 末端一致で分類
# usage: diag73.py <none.fq.gz> <arm.fq.gz> <sample> <mate> <out.tsv>
import gzip, sys, re
none_p, arm_p, S, MATE, OUT = sys.argv[1:6]
CANDS = ["GCTAATCATTGCTTTTTCGTGCGCCGCTTCAACATGGG",   # RLBtso
         "CCCATGTTGAAGCGGCGCACGAAAAAGCAATGATTAGC",   # RLBtsorc
         "TTTTTCGTGCGCCGCTTCAAC",                    # RLB RT 19bp
         "GTTGAAGCGGCGCACGAAAAA"]                    # rc(RT)
def rc(s): return s.translate(str.maketrans("ACGT","TGCA"))[::-1]
K13 = set()
for a in CANDS[:2]:
    for x in (a[:13], a[-13:]): K13.add(x); K13.add(rc(x))
for a in CANDS[2:]:
    K13.add(a[:13]); K13.add(a[-13:]); K13.add(rc(a[:13])); K13.add(rc(a[-13:]))
pat13 = re.compile("|".join(sorted(K13)))
# 末端 10-12bp 一致: 5' 端 = 候補末尾 k / 3' 端 = 候補先頭 k（候補・rc 双方）
def endmatch(s):
    L = len(s)
    for a in CANDS:
        for b in (a, rc(a)):
            lb = len(b)
            for k in (12, 11, 10):
                if L >= k and s[:k] == b[lb-k:]: return ("5p", k)
                if L >= k and s[L-k:] == b[:k]: return ("3p", k)
    return (None, 0)

store = {}  # name -> (trace, seq)  noTSO のみ保持
with gzip.open(none_p, "rt") as f:
    while True:
        h = f.readline()
        if not h: break
        s = f.readline().strip(); f.readline(); f.readline()
        name = h.split(None,1)[0][1:]
        if not pat13.search(s): store[name] = s

changed = {}   # name -> delta
with gzip.open(arm_p, "rt") as f:
    while True:
        h = f.readline()
        if not h: break
        s = f.readline().strip(); f.readline(); f.readline()
        name = h.split(None,1)[0][1:]
        if name in store:
            if s != store[name]:
                changed[name] = len(s) - len(store[name])
present = set()
# 上記 changed は store 内（noTSO）のみ。dropout = store にあるが arm に無い
# 再スキャンは避けるため arm 側 present を別途集める（1 pass 追加）
with gzip.open(arm_p, "rt") as f:
    while True:
        h = f.readline()
        if not h: break
        f.readline(); f.readline(); f.readline()
        name = h.split(None,1)[0][1:]
        if name in store: present.add(name)
dropped = set(store) - present

import collections
def classify(names):
    cnt = collections.Counter(); khist = collections.Counter()
    for nm in names:
        pos, k = endmatch(store[nm])
        if pos: cnt["endmatch_%dbp_%s" % (k,pos)] += 1
        else: cnt["no_endmatch_10_12"] += 1
    return cnt, khist
c_ch, _ = classify(changed.keys())
c_dr, _ = classify(dropped)
tot_ch, tot_dr = len(changed), len(dropped)
with open(OUT, "w") as f:
    f.write("sample\tmate\tn_noTSO\tchanged\tdropped\tcategory\tcount\n")
    for cat, c in sorted(c_ch.items()):
        f.write(f"{S}\t{MATE}\t{len(store)}\t{tot_ch}\t{tot_dr}\tchanged:{cat}\t{c}\n")
    for cat, c in sorted(c_dr.items()):
        f.write(f"{S}\t{MATE}\t{len(store)}\t{tot_ch}\t{tot_dr}\tdropped:{cat}\t{c}\n")
# 例: no_endmatch の changed を 5 本出力
i = 0
with open(OUT + ".exemplars", "w") as f:
    for nm in changed:
        pos, k = endmatch(store[nm])
        if pos is None and i < 5:
            old = store[nm]
            f.write(f"{nm}\toldlen={len(old)}\tdelta={changed[nm]}\t5p={old[:40]}\t3p={old[-40:]}\n")
            i += 1
print(f"DIAG_DONE {S} {MATE} noTSO={len(store)} changed={tot_ch} dropped={tot_dr}", flush=True)
