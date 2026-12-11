#!/usr/bin/env python3
# end70b.py — 断片端一致＋内部出現位置分布（end70.py の追測版）
# 用法: end70b.py <in.fastq[.gz]> <label> <cand1=cand2=...>
# 出力: 各候補について
#   suf5_k  : リード 5' 端が候補の「末尾 k bp」に完全一致（最長 k）のヒスト k=13..len と n_suf5_13
#   pre3_k  : リード 3' 端が候補の「先頭 k bp」に完全一致のヒスト と n_pre3_13
#   posbins : 候補 13-mer（先頭13/末尾13）の初回出現位置を 5' 距離で bin 集計
#             bins = [0,13,30,60,100,150,250,400,1000,inf) と 3' 距離同 bin
import gzip, sys
def rc(s): return s[::-1].translate(str.maketrans("ACGT", "TGCA"))
path, label = sys.argv[1], sys.argv[2]
CANDS = [c.split("=") for c in sys.argv[3].split(",")]
op = gzip.open if path.endswith(".gz") else open
BINS = [0, 13, 30, 60, 100, 150, 250, 400, 1000]

def dist_from_pos(pos, L):  # 5' distance bins count
    out = [0]*(len(BINS)+1)
    for b in range(len(BINS)):
        pass
    return out

def binidx(d):
    for b in range(len(BINS)-1, -1, -1):
        if d >= BINS[b]: return b
    return 0

n = 0
S5 = {c: [0]*(L+1) for c, s in CANDS for L in [len(s)]}
P3 = {c: [0]*(len(s)+1) for c, s in CANDS}
n5 = {c: 0 for c, s in CANDS}
n3 = {c: 0 for c, s in CANDS}
pb5 = {c: [0]*(len(BINS)+1) for c, s in CANDS}
pb3 = {c: [0]*(len(BINS)+1) for c, s in CANDS}
with op(path, "rt") as f:
    while True:
        h = f.readline()
        if not h: break
        s = f.readline().strip(); f.readline(); f.readline()
        L = len(s); n += 1
        for c, a in CANDS:
            la = len(a)
            # 5' 端 = 候補末尾 k bp 一致（最長・k=13 一致リードのみ詳細ループ）
            if L >= 13 and s[:13] == a[la-13:]:
                kmax = 13
                for k in range(min(la, L), 13, -1):
                    if s[:k] == a[la-k:]:
                        kmax = k; break
                S5[c][kmax] += 1; n5[c] += 1
            # 3' 端 = 候補先頭 k bp 一致（最長）
            if L >= 13 and s[L-13:] == a[:13]:
                kmax3 = 13
                for k in range(min(la, L), 13, -1):
                    if s[L-k:] == a[:k]:
                        kmax3 = k; break
                P3[c][kmax3] += 1; n3[c] += 1
            # 内部出現位置（先頭13bp / 末尾13bp の 13-mer の初回出現）
            w = a[:13]
            p = s.find(w)
            if p >= 0: pb5[c][binidx(min(p, L-13))] += 1
            w2 = a[-13:]
            p2 = s.find(w2)
            if p2 >= 0: pb3[c][binidx(min(p2, L-13))] += 1
print(f"# end70b label={label} file={path} n={n}")
print("# bins(5' distance of first occ of cand[:13]) = " + ":".join(str(b) for b in BINS) + ":inf")
for c, a in CANDS:
    print(f"{c}\t{a}\tn_suf5_13={n5[c]}\tn_pre3_13={n3[c]}")
    print(f"  suf5_hist(13..{len(a)})=" + ":".join(str(S5[c][k]) for k in range(13, len(a)+1)))
    print(f"  pre3_hist(13..{len(a)})=" + ":".join(str(P3[c][k]) for k in range(13, len(a)+1)))
    print(f"  pos5_bins=" + ":".join(str(x) for x in pb5[c]))
    print(f"  pos3_bins=" + ":".join(str(x) for x in pb3[c]))
