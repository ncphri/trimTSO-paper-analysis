#!/usr/bin/env python3
# run_eb1129.py : real_eb.py の採点ロジックを verbatim 流用（res13窓13bp、短TSO末端1-12bp k>=4 完全/<=1mm、消失ペア、zero mate）
# 用法: run_eb1129.py <sample_label> arm1:R1path:R2path arm2:...   （none arm も同じ形式で渡す）
import gzip, sys
# paper variant (ext70): ADAPS = Rapid SMART-9N RLB TSO pair (PMC10189296)
TSOF = "GCTAATCATTGCTTTTTCGTGCGCCGCTTCAACATGGG"
def rc(s): return s.translate(str.maketrans("ACGT", "TGCA"))[::-1]
TSOR = rc(TSOF)
WIN = [TSOF[i:i+13] for i in range(len(TSOF)-9)] + [TSOR[i:i+13] for i in range(len(TSOR)-9)]
WIN13 = [w for w in WIN if len(w)==13]
WINSH = [w for w in WIN if len(w)<13]
assert set(WIN) == set(WIN13) | set(WINSH)
ADAPS = (TSOF, TSOR)
def short5(r):
    for k in range(12,0,-1):
        h=r[:k]
        for A in ADAPS:
            if h==A[-k:]: return k
    return 0
def short3(r):
    for k in range(12,0,-1):
        t=r[-k:]
        for A in ADAPS:
            if t==A[:k]: return k
    return 0
def short5_1mm(r):
    for k in range(12,0,-1):
        h=r[:k]
        for A in ADAPS:
            if sum(1 for a,b in zip(h,A[-k:]) if a!=b)<=1: return k
    return 0
def short3_1mm(r):
    for k in range(12,0,-1):
        t=r[-k:]
        for A in ADAPS:
            if sum(1 for a,b in zip(t,A[:k]) if a!=b)<=1: return k
    return 0
def scan(p):
    n=zero=res=0; e13=sh=shonly=0; s5b=s3b=s5mb=s3mb=0; h5=[0]*13; h3=[0]*13
    with gzip.open(p,"rt") as f:
        while True:
            h=f.readline()
            if not h: break
            s=f.readline().strip(); f.readline(); f.readline()
            n+=1
            if len(s)==0: zero+=1; continue
            f13=any(w in s for w in WIN13); fsh=any(w in s for w in WINSH)
            if f13: e13+=1
            if fsh: sh+=1
            if f13 or fsh: res+=1
            if fsh and not f13: shonly+=1
            k5=short5(s); k3=short3(s)
            if k5>=4: s5b+=1
            if k5: h5[k5]+=1
            if k3>=4: s3b+=1
            if k3: h3[k3]+=1
            if short5_1mm(s)>=4: s5mb+=1
            if short3_1mm(s)>=4: s3mb+=1
    return dict(n=n,zero=zero,res=res,e13=e13,sh=sh,shonly=shonly,s5b=s5b,s3b=s3b,s5mb=s5mb,s3mb=s3mb,h5=h5,h3=h3)
S = sys.argv[1]
ARMS = []
for a in sys.argv[2:]:
    parts = a.split(":")
    ARMS.append((parts[0], parts[1], parts[2]))
print(f"# sample={S}")
print("sample\tarm\tmate\tn\tzero\tres13%\texact13%\tshort1012%\tshortonly%\ts5_k4%\ts3_k4%\ts5m_k4%\ts3m_k4%\ts5_hist\ts3_hist", flush=True)
for arm,p1,p2 in ARMS:
    try:
        for mate,p in (("R1",p1),("R2",p2)):
            d=scan(p); m=max(d["n"],1)
            print(f"{S}\t{arm}\t{mate}\t{d['n']}\t{d['zero']}\t{100*d['res']/m:.2f}\t{100*d['e13']/m:.2f}\t{100*d['sh']/m:.2f}\t{100*d['shonly']/m:.2f}\t"
                  f"{100*d['s5b']/m:.2f}\t{100*d['s3b']/m:.2f}\t{100*d['s5mb']/m:.2f}\t{100*d['s3mb']/m:.2f}\t"
                  f"{':'.join(map(str,d['h5']))}\t{':'.join(map(str,d['h3']))}", flush=True)
    except FileNotFoundError as e:
        print(f"{S}\t{arm}\tMISSING\t{e}", flush=True)
for arm,p1,p2 in ARMS:
    if arm=="none": continue
    try:
        z=n=0
        f1=gzip.open(p1,"rt"); f2=gzip.open(p2,"rt")
        while True:
            h1=f1.readline()
            if not h1: break
            s1=f1.readline(); f1.readline(); f1.readline()
            f2.readline(); s2=f2.readline(); f2.readline(); f2.readline()
            n+=1
            if len(s1.strip())==0 or len(s2.strip())==0: z+=1
        f1.close(); f2.close()
        print(f"LOST\t{S}\t{arm}\tpairs={n}\tlost={z}\tlost%={100*z/max(n,1):.3f}", flush=True)
    except FileNotFoundError:
        print(f"LOST\t{S}\t{arm}\tMISSING", flush=True)
print("RUN_EB1129_DONE", file=sys.stderr)
