#!/usr/bin/env python3
# nameside59.py — trimTSO 出力 loose59 ヒットリード名ファイル（name\tseq）を side×res13 層別に再分類
import glob, collections, re
TSOF="AAGCAGTGGTATCAACGCAGAGTACATGGG"
def rc(s): return s[::-1].translate(str.maketrans("ACGT","TGCA"))
TSOR=rc(TSOF)
W13=[A[i:i+13] for A in (TSOF,TSOR) for i in range(18)]
PAIR=re.compile(r"([^\t]+?)\t([ACGTN]+)(?=(?:[^\tACGTN])|$)")
def parse(ln):
    # 復元: name1\tseq1name2\tseq2... — seq は [ACGTN]+、名前はそれ以外を含む
    toks=ln.rstrip("\n").split("\t")
    out=[]; 
    if len(toks)<2: return out
    name=toks[0]
    for t in toks[1:-1]:
        m=re.match(r"([ACGTN]+)(.*)$", t)
        if not m:  # 前の seq が空だった等
            name=name+"\t"+t; continue
        out.append((name, m.group(1))); name=m.group(2)
    m=re.match(r"([ACGTN]+)$", toks[-1])
    if m: out.append((name, m.group(1)))
    return out
c=collections.Counter(); ex=[]
for fn in glob.glob("work/ext59/names/looseP_*.tsv"):
    for ln in open(fn):
        for nm,s in parse(ln):
            L=len(s)
            res=any(w in s for w in W13)
            hit5=hit3=hitE=False
            ends=[(0,min(54,L))] if L<=100 else [(0,min(54,L)),(max(0,L-54),L)]
            for (g0,g1) in ends:
                w=s[g0:g1]
                for i in range(len(w)-3):
                    q=w[i:i+4]
                    for A in (TSOF,TSOR):
                        for a0 in range(18):
                            if A[a0:a0+4]!=q: continue
                            pp=g0+i-a0
                            if pp<0 or pp+13>L: continue
                            if pp>50 and pp+13<L-50: continue
                            mm=sum(1 for t in range(13) if s[pp+t]!=A[a0+t])
                            if mm>2: continue
                            if pp<=3: hit5=True
                            elif pp+13>=L-3: hit3=True
                            else: hitE=True
            key=("res13pos" if res else "res13neg","F5" if hit5 else ("F3" if hit3 else ("edge" if hitE else "none")))
            c[key]+=1
            if key==("res13neg","F5"): ex.append((fn.split("_")[-1][4:-4], nm, s[:60]))
for k in sorted(c): print(k, c[k])
print("total", sum(c.values()))
print("--- res13neg F5 サンプル 20 本:")
for e in ex[:20]: print(*e, sep="\t")
