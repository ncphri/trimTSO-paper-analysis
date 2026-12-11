#!/usr/bin/env python3
# end70c.py — サンプル別・mate 別 末端実測（完全版）
# 用法: end70c.py <in.fastq[.gz]> <label> <c1=s1,c2=s2,...>
# 指標（各候補・閾 13bp 以上・最長一致長でヒスト）:
#   pre5 : 5' 端 = 候補の先頭 k bp 一致（リードがアダプタ先頭から始まる）
#   suf5 : 5' 端 = 候補の末尾 k bp 一致（断片アダプタが 5' に残る）
#   pre3 : 3' 端 = 候補の先頭 k bp 一致（3' 端でアダプタjunction ちょうど）
#   suf3 : 3' 端 = 候補の末尾 k bp 一致（リードがアダプタ末尾で終わる）
#   n_any: 候補[:13] または 候補[-13:] が内部含むリード数
import gzip, sys
path, label = sys.argv[1], sys.argv[2]
CANDS = [c.split("=", 1) for c in sys.argv[3].split(",")]
op = gzip.open if path.endswith(".gz") else open
n = 0
res = {}
for c, a in CANDS:
    la = len(a)
    res[c] = dict(a=a, pre5=[0]*(la+1), suf5=[0]*(la+1), pre3=[0]*(la+1), suf3=[0]*(la+1), any=0)
with op(path, "rt") as f:
    while True:
        h = f.readline()
        if not h: break
        s = f.readline().strip(); f.readline(); f.readline()
        L = len(s); n += 1
        if L < 13: continue
        for item in CANDS:
            c, a = item
            la = len(a)
            d = res[c]
            # pre5: s[:k]==a[:k]
            if s[:13] == a[:13]:
                k = 13
                while k < min(la, L) and s[k] == a[k]: k += 1
                d["pre5"][k] += 1
            # suf5: s[:k]==a[la-k:]
            if s[:13] == a[la-13:]:
                k = 13
                # 最長 k を上から探す（k>13 のみ追加比較）
                for kk in range(min(la, L), 13, -1):
                    if s[:kk] == a[la-kk:]:
                        k = kk; break
                d["suf5"][k] += 1
            # pre3: s[L-k:]==a[:k]
            if s[L-13:] == a[:13]:
                k = 13
                for kk in range(min(la, L), 13, -1):
                    if s[L-kk:] == a[:kk]:
                        k = kk; break
                d["pre3"][k] += 1
            # suf3: s[L-k:]==a[la-k:]
            if s[L-13:] == a[la-13:]:
                k = 13
                for kk in range(min(la, L), 13, -1):
                    if s[L-kk:] == a[la-kk:]:
                        k = kk; break
                d["suf3"][k] += 1
            if a[:13] in s or a[-13:] in s: d["any"] += 1
print(f"# end70c label={label} file={path} n={n}")
for c in res:
    d = res[c]; la = len(d["a"])
    def tot(x): return sum(d[x][13:])
    print(f"{c}\t{d['a']}")
    print(f"  pre5_13={tot('pre5')}\tsuf5_13={tot('suf5')}\tpre3_13={tot('pre3')}\tsuf3_13={tot('suf3')}\tn_any13={d['any']}")
    print(f"  pre5_hist=" + ":".join(str(d["pre5"][k]) for k in range(13, la+1)))
    print(f"  suf5_hist=" + ":".join(str(d["suf5"][k]) for k in range(13, la+1)))
    print(f"  pre3_hist=" + ":".join(str(d["pre3"][k]) for k in range(13, la+1)))
    print(f"  suf3_hist=" + ":".join(str(d["suf3"][k]) for k in range(13, la+1)))
