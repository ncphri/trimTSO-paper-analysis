#!/usr/bin/env python3
# agg_stats66.py — ext66: 除去後データの wide 表＋ 主要検定 3 つ（§9 凍結規則 verbatim）＋ 型別表
#   wide: res13% = R1/R2 リード数加重平均（内部 wide47 verbatim 規約）・lost% = LOST 行・
#         classified% = k2_classified66.tsv（C行/全行）
#   検定: ① res13 trimTSO vs x10（優位性・両側精密 Wilcoxon 2^n 完全列挙・HL+正確反転 CI）
#         ② classified% trimTSO vs x10 TOST δ=±0.1pp（優位主張禁止規則継承）
#         ③ lost% trimTSO vs x10（安全性）＝ m=3 Holm
#         感度分析: res13% log 比対応付き t（事後＝ext53 と同一扱い）
#   対象: primary = Set B 10（元検定と同一ライブラリー集合・直接比較可能）＋ 参考 = 全 16
# 読み取り/書き込み: work/ext66/ のみ
import math, itertools, statistics, glob, os
from collections import defaultdict
W = "work/ext66"
OUT = f"{W}/out"
SETB = ["S20260175-T_S1","S20260277-N_S1","S20260283-T_S7","S20260313-T_S37",
        "S20260289-C_S13","NC_S96","S20260176-F_S2",
        "S20260307-N_S31","S20260308-N_S32","S20260321-N_S45"]
ALL16 = ["20220010_S2","20220011_S3","20220012_S4","NC_S96","S20260175-T_S1","S20260176-F_S2",
         "S20260277-N_S1","S20260283-T_S7","S20260289-C_S13","S20260299-U_S23","S20260307-N_S31",
         "S20260308-N_S32","S20260313-T_S37","S20260318-T_S42","S20260320-T_S44","S20260321-N_S45"]
ARMS = ["none","trimTSO","redacted","x10"]
M = defaultdict(dict)   # (sample,arm) -> metric

def median(v):
    v = sorted(v); n = len(v)
    return v[n//2] if n%2 else (v[n//2-1]+v[n//2])/2.0

# ---- eb1129: res13%（加重）+ zero + lost ----
res_acc = defaultdict(lambda: defaultdict(lambda: [0.0, 0]))
zero_acc = defaultdict(lambda: defaultdict(int))
for f in sorted(glob.glob(f"{W}/score/eb1129_*.tsv")):
    for l in open(f):
        l = l.rstrip("\n")
        if not l or l.startswith("#") or l.startswith("sample\t"): continue
        r = l.split("\t")
        if r[0] == "LOST":
            s, arm = r[1], r[2]
            pairs = int(r[3].split("=")[1]); lost = int(r[4].split("=")[1])
            M[(s,arm)]["lost_pairs"] = lost; M[(s,arm)]["input_pairs"] = pairs
            M[(s,arm)]["lost_pct"] = 100.0*lost/max(pairs,1)
            continue
        if len(r) < 6 or r[2] not in ("R1","R2"): continue
        s, arm, n, zero, pct = r[0], r[1], int(float(r[3])), int(float(r[4])), float(r[5])
        res_acc[s][arm][0] += pct*n; res_acc[s][arm][1] += n
        zero_acc[s][arm] += zero
for s in res_acc:
    for arm,(ps,n) in res_acc[s].items():
        if n: M[(s,arm)]["res13_pct"] = ps/n
for s in zero_acc:
    for arm,z in zero_acc[s].items():
        M[(s,arm)]["zero_mate_reads"] = z

# ---- classified% ----
for l in open(f"{OUT}/k2_classified66.tsv"):
    p = l.split()
    s, arm = p[0], p[1]
    kv = dict(x.split("=",1) for x in p[2:])
    M[(s,arm)]["k2_classified_pct"] = float(kv["pct"])
    M[(s,arm)]["k2_total_pairs"] = int(kv["total"])

# ---- wide 表 ----
with open(f"{OUT}/wide66.tsv","w") as fo:
    cols = ["res13_pct","lost_pct","lost_pairs","input_pairs","zero_mate_reads","k2_classified_pct","k2_total_pairs"]
    fo.write("sample\tarm\t"+"\t".join(cols)+"\n")
    for s in ALL16:
        for a in ARMS:
            d = M[(s,a)]
            fo.write(s+"\t"+a+"\t"+"\t".join(f"{d[c]:.4f}" if isinstance(d.get(c),float) else str(d.get(c,"")) for c in cols)+"\n")
print("wide66.tsv written", flush=True)

# ---- 統計（内部凍結規則 verbatim ロジック）----
def ranks(vals):
    order = sorted(range(len(vals)), key=lambda i: abs(vals[i]))
    rk = [0.0]*len(vals); i = 0
    while i < len(order):
        j = i
        while j+1 < len(order) and abs(vals[order[j+1]]) == abs(vals[order[i]]): j += 1
        avg = (i+j)/2.0 + 1
        for k in range(i, j+1): rk[order[k]] = avg
        i = j+1
    return rk

def wilcoxon(diffs):
    d = [x for x in diffs if x != 0.0]
    n = len(d)
    if n == 0: return None
    rk = ranks(d)
    Wp = sum(r for r,x in zip(rk,d) if x > 0)
    Wv = min(Wp, sum(rk)-Wp)
    cnt = 0; tot = 0
    for signs in itertools.product([0,1], repeat=n):
        t = sum(r for r,s in zip(rk,signs) if s)
        tt = min(t, sum(rk)-t)
        tot += 1
        if tt <= Wv + 1e-9: cnt += 1
    return dict(n_nonzero=n, n_pos=sum(1 for x in diffs if x>0), n_neg=sum(1 for x in diffs if x<0),
                W=Wv, p_value=cnt/tot, median_diff=median(diffs))

def oneps(d, direction):
    dd = [x for x in d if x != 0.0]
    if not dd: return None, None
    rk = ranks(dd)
    Tp = sum(r for r,x in zip(rk,dd) if x > 0)
    cnt = defaultdict(int); tot = 1 << len(dd)
    for signs in itertools.product([0,1], repeat=len(dd)):
        cnt[sum(r for r,s in zip(rk,signs) if s)] += 1
    if direction == "gt":
        return sum(v for t,v in cnt.items() if t >= Tp - 1e-9)/tot, Tp
    return sum(v for t,v in cnt.items() if t <= Tp + 1e-9)/tot, Tp

def hl_ci(d, alpha=0.05):
    dd = [x for x in d if x != 0.0]
    n = len(dd)
    if n == 0: return None, None, None
    wa = sorted((a+b)/2.0 for i,a in enumerate(dd) for b in dd[i:])
    N = len(wa); hl = median(wa)
    cnt2 = defaultdict(int)
    for signs in itertools.product([0,1], repeat=n):
        cnt2[sum(i+1 for i,sg in enumerate(signs) if sg)] += 1
    tot2 = 1 << n
    cum = 0; k = -1
    for t in range(0, n*(n+1)//2 + 1):
        if cum + cnt2.get(t,0) <= (alpha/2)*tot2 + 1e-9:
            cum += cnt2.get(t,0); k = t
        else: break
    lo = wa[k] if 0 <= k < N else wa[0]
    hi = wa[N-1-k] if k >= 0 and 0 <= N-1-k < N else wa[-1]
    return hl, lo, hi

def tost(d, delta):
    pu, _ = oneps([x + delta for x in d], "gt")
    pl, _ = oneps([x - delta for x in d], "lt")
    if pu is None or pl is None: return None, None, None
    return max(pu, pl), pu, pl

def ttest_paired(logs):
    n = len(logs); m = sum(logs)/n
    sd = statistics.stdev(logs)
    se = sd/math.sqrt(n); t = m/se; df = n-1
    # 両側 p（正則不完全ベータ・連分数）
    def betacf(a,b,x):
        MAXIT,EPS,FPMIN=200,3e-12,1e-300
        qab,qap,qam=a+b,a+1.0,a-1.0
        c=1.0; d=1.0-qab*x/qap
        if abs(d)<FPMIN: d=FPMIN
        d=1.0/d; h=d
        for m2i in range(1,MAXIT+1):
            m2=2*m2i
            aa=m2i*(b-m2i)*x/((qam+m2)*(a+m2))
            d=1.0+aa*d
            if abs(d)<FPMIN: d=FPMIN
            c=1.0+aa/c
            if abs(c)<FPMIN: c=FPMIN
            d=1.0/d; h*=d*c
            delta=d*c
            if abs(delta-1.0)<EPS: break
        return h
    def betai(a,b,x):
        if x<=0: return 0.0
        if x>=1: return 1.0
        lbeta=math.lgamma(a+b)-math.lgamma(a)-math.lgamma(b)+a*math.log(x)+b*math.log(1-x)
        bt=math.exp(lbeta)
        if x < (a+1)/(a+b+2): return bt*betacf(a,b,x)/a
        return 1.0-bt*betacf(b,a,1-x)/b
    p = betai(df/2.0, 0.5, df/(df+t*t))
    tcrit = 2.262157163 if df==9 else None
    ci = None
    if tcrit: ci = (m - tcrit*se, m + tcrit*se)
    return dict(n=n, mean_log=m, geo_ratio=math.exp(m), se=se, t=t, df=df, p=p, ci95=ci)

rows = []
def cell(label, samples, metric, mode):
    a = []; b = []
    for s in samples:
        va = M[(s,"trimTSO")].get(metric); vb = M[(s,"x10")].get(metric)
        if va is None or vb is None: continue
        a.append(va); b.append(vb)
    d = [x-y for x,y in zip(a,b)]
    out = dict(label=label, metric=metric, n=len(d),
               med_trimTSO=median(a), med_x10=median(b), med_diff=median(d))
    if mode in ("wilcox","both"):
        w = wilcoxon(d); out.update(w or {})
    if mode in ("tost","both"):
        t,pu,pl = tost(d, 0.1); out["p_TOST"]=t; out["p_neg"]=pu; out["p_pos"]=pl
        hl,lo,hi = hl_ci(d); out["HL"]=hl; out["CI_lo"]=lo; out["CI_hi"]=hi
    return out, d

res_rows = []
for lab, samples in [("trimTSO_vs_x10_res13_SetB10",SETB), ("trimTSO_vs_x10_lost_SetB10",SETB),
                     ("trimTSO_vs_x10_classified_SetB10",SETB),
                     ("trimTSO_vs_x10_res13_all16",ALL16), ("trimTSO_vs_x10_lost_all16",ALL16),
                     ("trimTSO_vs_x10_classified_all16",ALL16)]:
    metric = "res13_pct" if "res13" in lab else ("lost_pct" if "lost" in lab else "k2_classified_pct")
    mode = "both" if "classified" in lab else "wilcox"
    c, d = cell(lab, samples, metric, mode)
    res_rows.append((lab, c, d))

# Holm（SetB10 の 3 セル・m=3）
prim = [r for r in res_rows if r[0].endswith("SetB10")]
ps = []
for lab, c, d in prim:
    if lab.endswith("classified_SetB10"):
        p = c.get("p_TOST")   # TOST は Holm 合成しない（§9 凍結＝優位主張禁止・同等性のみ）
    else:
        p = c.get("p_value")
    ps.append(p)
order = sorted(range(3), key=lambda i: ps[i])
holm = [None]*3
prev = 0.0
for rank, i in enumerate(order):
    val = min(1.0, (3-rank)*ps[i]); prev = max(prev, val); holm[i] = prev

# 感度分析（log 比・SetB10）
logs = []
for s in SETB:
    vp = M[(s,"trimTSO")].get("res13_pct"); vx = M[(s,"x10")].get("res13_pct")
    if vp and vx: logs.append(math.log(vp/vx))
sens = ttest_paired(logs) if len(logs) >= 3 else None

with open(f"{OUT}/narrowed_primary66.tsv","w") as fo:
    fo.write("label\tn\tmed_trimTSO\tmed_x10\tmed_diff\tn_pos\tn_neg\tW\tp_value\tp_TOST\tp_neg\tp_pos\tHL\tCI_lo\tCI_hi\tholm_p\n")
    for (lab, c, d), hp in zip(prim, holm):
        fo.write("\t".join(str(c.get(k,"")) for k in ("label","n","med_trimTSO","med_x10","med_diff","n_pos","n_neg","W","p_value","p_TOST","p_neg","p_pos","HL","CI_lo","CI_hi"))+"\t"+f"{hp:.6f}"+"\n")
    for lab, c, d in res_rows:
        if lab.endswith("all16"):
            fo.write("\t".join(str(c.get(k,"")) for k in ("label","n","med_trimTSO","med_x10","med_diff","n_pos","n_neg","W","p_value","p_TOST","p_neg","p_pos","HL","CI_lo","CI_hi"))+"\t\n")
    if sens:
        fo.write(f"sensitivity_log_ratio_t\t{ sens['n'] }\tmean_log={sens['mean_log']:.4f}\tgeo_ratio={sens['geo_ratio']:.4f}\tt={sens['t']:.3f}\tdf={sens['df']}\tp={sens['p']:.6g}\tci95=[{sens['ci95'][0]:.3f},{sens['ci95'][1]:.3f}]\n")
print(open(f"{OUT}/narrowed_primary66.tsv").read())

# ---- 型別表（none アーム母集団・posclass66.tsv）----
# cols: label arm mate ntot nres + COLS(8) + SUBS(7) + f30
COLS = ["at_5p","near5p_junk","at_3p","internal:next_TSO","internal:adapter_prefix",
        "internal:diverged_mid","internal:polyA","internal:other"]
SUBS = ["p5_full","p5_suf","p5_prediv","p3_full","p3_suf","p3_pre","p3_sufdiv"]
agg = defaultdict(lambda: defaultdict(int))
for l in open(f"{OUT}/posclass/posclass66.tsv"):
    p = l.rstrip("\n").split("\t")
    lab, arm, mate = p[0], p[1], p[2]
    if lab not in ALL16: continue
    vals = [int(x) for x in p[3:]]
    keys = ["ntot","nres"]+COLS+SUBS+["f30"]
    for k, v in zip(keys, vals): agg[arm][k] += v
TYPEMAP = {"A_p5_prediv":"p5_prediv","B_p5_suf":"p5_suf","D5_full":"p5_full",
           "D3_full":"p3_full","C_suf_p3_suf":"p3_suf","C_pre_p3_pre":"p3_pre","C_sufdiv":"p3_sufdiv"}
with open(f"{OUT}/types66_none.tsv","w") as fo:
    fo.write("type\tcol\tn\tpct_res13\tpct_all\n")
    nd = agg["none"]
    for t, col in TYPEMAP.items():
        n = nd[col]
        fo.write(f"{t}\t{col}\t{n}\t{100.0*n/max(nd['nres'],1):.2f}\t{100.0*n/max(nd['ntot'],1):.2f}\n")
    fo.write(f"TOTAL\tres13\t{nd['nres']}\t100.00\t{100.0*nd['nres']/max(nd['ntot'],1):.2f}\n")
    fo.write(f"TOTAL\tall_reads\t{nd['ntot']}\t\t\n")
print(open(f"{OUT}/types66_none.tsv").read())

# ---- アーム別 terminal 残存＋ res13 総残存（16 ライブリー合計）----
with open(f"{OUT}/arms_terminal66.tsv","w") as fo:
    fo.write("arm\tntot\tnres\tat_5p\tat_3p\tterminal_sum\tnear5p_junk\tinternal_sum\tf30\n")
    for arm in ARMS:
        d = agg[arm]
        isum = sum(d[c] for c in COLS if c.startswith("internal:"))
        term = d["at_5p"]+d["at_3p"]
        fo.write(f"{arm}\t{d['ntot']}\t{d['nres']}\t{d['at_5p']}\t{d['at_3p']}\t{term}\t{d['near5p_junk']}\t{isum}\t{d['f30']}\n")
print(open(f"{OUT}/arms_terminal66.tsv").read())
print("AGG_STATS66_DONE", flush=True)
