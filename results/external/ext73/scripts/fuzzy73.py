#!/usr/bin/env python3
# fuzzy73.py — noTSO(13bp 痕跡なし) changed リードの除去断片を アダプタ窓と照合
# 分類: exact10_12 / fuzzy_stub(Hamming<=2) / no_signal(=誤切断の上界)
# usage: fuzzy73.py <none.fq.gz> <arm.fq.gz> <sample> <arm> <out.tsv>
import gzip, sys, re, collections
none_p, arm_p, S, ARM, OUT = sys.argv[1:6]
CANDS = ["GCTAATCATTGCTTTTTCGTGCGCCGCTTCAACATGGG",
         "CCCATGTTGAAGCGGCGCACGAAAAAGCAATGATTAGC",
         "TTTTTCGTGCGCCGCTTCAAC", "GTTGAAGCGGCGCACGAAAAA"]
def rc(s): return s.translate(str.maketrans("ACGT","TGCA"))[::-1]
K13 = set()
for a in CANDS:
    for x in (a[:13], a[-13:]): K13.add(x); K13.add(rc(x))
pat13 = re.compile("|".join(sorted(K13)))
def exact1012(s):
    L = len(s)
    for a in CANDS:
        for b in (a, rc(a)):
            lb = len(b)
            for k in (12, 11, 10):
                if L >= k and (s[:k] == b[lb-k:] or s[L-k:] == b[:k]): return True
    return False
def ham(a, b):
    return sum(1 for x, y in zip(a, b) if x != y)
def fuzzy(seg, side):
    # side='5p': 除去断片は候補の末尾 d-bp（候補 or rc）に Hamming<=2
    # side='3p': 除去断片は候補の先頭 d-bp
    d = len(seg)
    if d < 6 or d > 15: return False
    for a in CANDS:
        for b in (a, rc(a)):
            lb = len(b)
            ref = b[lb-d:] if side == "5p" else b[:d]
            if ham(seg, ref) <= 2: return True
    return False

store = {}
with gzip.open(none_p, "rt") as f:
    while True:
        h = f.readline()
        if not h: break
        s = f.readline().strip(); f.readline(); f.readline()
        n = h.split(None,1)[0][1:]
        if not pat13.search(s): store[n] = s
cnt = collections.Counter(); ex = []
with gzip.open(arm_p, "rt") as f:
    while True:
        h = f.readline()
        if not h: break
        s = f.readline().strip(); f.readline(); f.readline()
        n = h.split(None,1)[0][1:]
        old = store.get(n)
        if old is None or s == old: continue
        if exact1012(old): cnt["exact10_12"] += 1; continue
        # 除去方向の決定
        if old.startswith(s):          # 3' 側が削られた
            seg = old[len(s):]; side = "3p"
        elif old.endswith(s):          # 5' 側が削られた
            seg = old[:len(old)-len(s)]; side = "5p"
        else:
            cnt["both_ends_or_internal"] += 1
            if len(ex) < 8: ex.append((n, len(old), len(s), old[:30], old[-30:], s[:30], s[-30:]))
            continue
        if fuzzy(seg, side): cnt[f"fuzzy_stub_{side}"] += 1
        else:
            cnt["no_signal"] += 1
            if len(ex) < 8: ex.append((n, len(old), len(s), seg, side, "", ""))
tot = sum(cnt.values())
with open(OUT, "w") as f:
    f.write("sample\tarm\tnoTSO_changed_total\tcategory\tcount\n")
    for k, v in sorted(cnt.items()):
        f.write(f"{S}\t{ARM}\t{tot}\t{k}\t{v}\n")
    f.write("# exemplars (no_signal/both_ends)\n")
    for e in ex:
        f.write("# " + "\t".join(map(str, e)) + "\n")
print(f"FUZZY_DONE {S} {ARM} total_changed_noTSO={tot} {dict(cnt)}", flush=True)
