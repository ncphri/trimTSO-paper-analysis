#!/usr/bin/env python3
# f5trace59.py — trimTSO 出力の res13neg ∧ 5'flush(13bp≤2mm) ヒットリードを、fp 入力（none）同名リードと突合。
#   trimmed5 = trimTSO が入力リードの 5' 側を変えた（出力が後方一致）／untouched5 = 5' は入力と同一。
#   使い方: f5trace59.py <label> <out_tsv> <inp_R1> <out_R1> [inp_R2 <out_R2> 省略可]
import gzip, sys, collections
TSOF="AAGCAGTGGTATCAACGCAGAGTACATGGG"
def rc(s): return s[::-1].translate(str.maketrans("ACGT","TGCA"))
TSOR=rc(TSOF)
ADAPS=(TSOF,TSOR)
W13=[A[i:i+13] for A in ADAPS for i in range(18)]
WLEN=13; MAXMM=2; EDGE=3; REGION=50; WIN=54
SEEDS=collections.defaultdict(list)
for ai,A in enumerate(ADAPS):
    for a0 in range(len(A)-WLEN+1):
        for d in (0,4,8): SEEDS[A[a0+d:a0+d+4]].append((ai,a0,d))
SEEDS=dict(SEEDS)
def f5hit(s):
    L=len(s)
    if L<WLEN: return None
    w=s[:min(WIN,L)]
    for i in range(len(w)-3):
        cand=SEEDS.get(w[i:i+4])
        if not cand: continue
        for (ai,a0,d) in cand:
            A=ADAPS[ai]; p=i-d
            if p<0 or p+13>L: continue
            mm=sum(1 for t in range(13) if s[p+t]!=A[a0+t])
            if mm<=2 and p<=EDGE: return True
    return None
def f3hit(s):
    L=len(s)
    if L<WLEN: return None
    g0=max(0,L-WIN); w=s[g0:]
    for i in range(len(w)-3):
        cand=SEEDS.get(w[i:i+4])
        if not cand: continue
        for (ai,a0,d) in cand:
            A=ADAPS[ai]; p=g0+i-d
            if p<0 or p+13>L: continue
            mm=sum(1 for t in range(13) if s[p+t]!=A[a0+t])
            if mm<=2 and p+13>=L-EDGE: return True
    return None
label,outp=sys.argv[1],sys.argv[2]
for k in range(3,len(sys.argv),2):
    pair=sys.argv[k:k+2]
    hits={}
    with gzip.open(pair[1],"rt") as f:
        while True:
            h=f.readline()
            if not h: break
            s=f.readline().strip(); f.readline(); f.readline()
            if any(w in s for w in W13): continue
            is5=f5hit(s); is3=f3hit(s) if not is5 else False
            if is5 or is3:
                hits[h.split()[0][1:]]= (s, "F5" if is5 else "F3")
    c=collections.Counter()
    with gzip.open(pair[0],"rt") as f:
        while True:
            h=f.readline()
            if not h: break
            s=f.readline().strip(); f.readline(); f.readline()
            nm=h.split()[0][1:]
            if nm not in hits: continue
            os_,side=hits[nm]
            pos=s.find(os_)
            if pos<0: cls="changed_other"
            elif pos==0: cls="untouched_5p"
            else: cls="trimmed_5p"
            c[(side,cls)] += 1
            c[(side,"found_in_input")] += 1
    with open(outp,"a") as fo:
        for kk,v in sorted(c.items()):
            fo.write(f"{label}\t{kk[0]}\t{kk[1]}\t{v}\n")
    print("F5TRACE_DONE", label, dict(c), flush=True)
