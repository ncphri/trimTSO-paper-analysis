#!/usr/bin/env python3
# build_stats31.py — ext31: x10 の kraken2 指標を ext25 の Set B 表に合流
#   ＋ Wilcoxon（2^n 完全 enumeration 精密検定・ext25 build_stats25.py verbatim）
#   ＋ Holm step-down 再計算（full / per-metric / primary23）
# primary23 = ext25 の primary ファミリー（主要ペア 6 × 主要指標 4 で埋まっている 20 検定）
#   に redacted−x10 の k2_classified_pct・c2u_reads・u2c_reads の 3 検定を追加した形（23 検定）
# 突合 = config A（x10 の k2 データを除いた ext25 と同一の 68 検定構成）を再計算し
#   ext25/out/wilcoxon_setB_results.tsv と行単位で完全一致確認
# 書き込み = work/ext31/out のみ
import os, math, itertools
from collections import defaultdict

W = "work/ext31"
OUT = f"{W}/out"
SETB = ["S20260175-T_S1","S20260277-N_S1","S20260283-T_S7","S20260313-T_S37",
        "S20260289-C_S13","NC_S96","S20260176-F_S2",
        "S20260307-N_S31","S20260308-N_S32","S20260321-N_S45"]
ARMS = ["none","x7","x9","x10"]

def norm(s):
    return s[:-len("_L001")] if s.endswith("_L001") else s

def tsv_lines(path):
    with open(path) as f:
        for l in f:
            l = l.rstrip("\n")
            if not l.strip() or l.startswith("#") or l.startswith("sample\t"):
                continue
            yield l.split("\t")

# M[sample][arm][metric] = value
M = {s: {a: {} for a in ARMS} for s in SETB}

def put(s, arm, metric, val):
    if s in M and arm in M[s]:
        M[s][arm][metric] = val

# ---- res13% / zero（R1+R2・n 重み平均 / 合計）+ lost（LOST 行）----
res_acc = defaultdict(lambda: defaultdict(lambda: [0.0, 0]))
zero_acc = defaultdict(lambda: defaultdict(int))
def absorb(path):
    for r in tsv_lines(path):
        if r[0] == "LOST":
            s = norm(r[1]); arm = r[2]
            if s not in M or arm not in M[s]: continue
            pairs = int(r[3].split("=")[1]); lost = int(r[4].split("=")[1])
            put(s, arm, "lost_pairs", lost)
            put(s, arm, "input_pairs", pairs)
            put(s, arm, "lost_pct", 100.0*lost/max(pairs,1))
            continue
        if len(r) < 6 or r[2] not in ("R1","R2"): continue
        s = norm(r[0]); arm = r[1]; n = int(float(r[3])); zero = int(float(r[4])); pct = float(r[5])
        if s not in M or arm not in M[s]: continue
        res_acc[s][arm][0] += pct*n; res_acc[s][arm][1] += n
        zero_acc[s][arm] += zero
for p in ["work/ext25/out/metrics_setB_4arm.tsv", "work/ext24/out/metrics_setB.tsv",
          "work/ext25/out/lost_none_setB.tsv"]:
    absorb(p)
for s in res_acc:
    for arm,(ps,n) in res_acc[s].items():
        if n: put(s, arm, "res13_pct", ps/n)
for s in zero_acc:
    for arm,z in zero_acc[s].items():
        put(s, arm, "zero_mate_reads", z)

# ---- kraken2 classified%（PARSE 行）＋ u2c/c2u/tx（DIFF 行）----
# 既存 4 アーム = ext25 のログ・x10 = 今回の parse31.log / diff31.log
for l in open("work/ext25/logs/kraken2_rerun25.log"):
    if l.startswith("PARSE "):
        p = l.split()
        s = norm(p[1]); arm = p[2]
        kv = dict(x.split("=",1) for x in p[3:])
        put(s, arm, "k2_classified_pct", float(kv["pct"]))
        put(s, arm, "k2_total_pairs", int(kv["total"]))
    elif l.startswith("DIFF "):
        p = l.split()
        s = norm(p[1]); arm = p[2]
        kv = dict(x.split("=",1) for x in p[3:] if "=" in x)
        put(s, arm, "u2c_reads", int(kv["u2c"]))
        put(s, arm, "c2u_reads", int(kv["c2u"]))
        put(s, arm, "tx_reads", int(kv["tx"]))
for l in open(f"{W}/logs/parse31.log"):
    if not l.startswith("PARSE "): continue
    p = l.split()
    s = norm(p[1]); arm = p[2]
    kv = dict(x.split("=",1) for x in p[3:])
    put(s, arm, "k2_classified_pct", float(kv["pct"]))
    put(s, arm, "k2_total_pairs", int(kv["total"]))
for l in open(f"{W}/logs/diff31.log"):
    if not l.startswith("DIFF "): continue
    p = l.split()
    s = norm(p[1]); arm = p[2]
    kv = dict(x.split("=",1) for x in p[3:] if "=" in x)
    put(s, arm, "u2c_reads", int(kv["u2c"]))
    put(s, arm, "c2u_reads", int(kv["c2u"]))
    put(s, arm, "tx_reads", int(kv["tx"]))
# none 側の u2c/c2u/tx = 0（定義上・ext25 と同じ扱い）
for s in M:
    if "u2c_reads" in M[s]["x10"]:
        for k in ("u2c_reads","c2u_reads","tx_reads"):
            M[s]["none"].setdefault(k, 0)

# ---- 完全性チェック ----
print("=== coverage (metric: n cells filled) ===")
METRICS = ["res13_pct","lost_pct","zero_mate_reads","k2_classified_pct","u2c_reads","c2u_reads","tx_reads"]
for m in METRICS:
    filled = [(s,a) for s in SETB for a in ARMS if m in M[s][a]]
    print(f"{m}: {len(filled)} cells")
    missing = [(s,a) for s in SETB for a in ARMS if m not in M[s][a]]
    if missing: print(f"  missing: {missing}")

# ---- wide 表（6 アーム・x9 の k2 系は空欄＝未実走）----
with open(f"{OUT}/persample_setB_wide31.tsv","w") as f:
    f.write("sample\tarm\t" + "\t".join(METRICS) + "\n")
    for s in SETB:
        for a in ARMS:
            d = M[s][a]
            f.write(f"{s}\t{a}\t" + "\t".join((("%.6g"%d[m]) if isinstance(d[m],float) else str(d[m])) if m in d else "" for m in METRICS) + "\n")

# ---- アーム別中央値 ----
def median(v):
    v = sorted(v); n = len(v)
    return v[n//2] if n%2 else (v[n//2-1]+v[n//2])/2.0
with open(f"{OUT}/arm_medians_31.tsv","w") as f:
    f.write("metric\t" + "\t".join(ARMS) + "\n")
    for m in METRICS:
        row = []
        for a in ARMS:
            vals = [M[s][a][m] for s in SETB if m in M[s][a]]
            row.append("%.6g" % median(vals) if vals else "-")
        f.write(m + "\t" + "\t".join(row) + "\n")

# ---- Wilcoxon（ext25 build_stats25.py verbatim）----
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
    npos = sum(1 for x in d if x>0); nneg = n-npos; nzero = len(diffs)-n
    if n <= 12:
        cnt = 0; tot = 0
        for signs in itertools.product([0,1], repeat=n):
            t = sum(r for r,s in zip(rk,signs) if s)
            tt = min(t, sum(rk)-t)
            tot += 1
            if tt <= Wv + 1e-9: cnt += 1
        p = cnt/tot
    else:
        mu = n*(n+1)/4.0
        srt = sorted(abs(x) for x in d)
        T = sum((t**3-t) for g in [len(list(grp)) for _,grp in itertools.groupby(srt)])
        sigma = math.sqrt(n*(n+1)*(2*n+1)/24.0 - T/48.0)
        z = (Wv - mu)/sigma if sigma else 0
        p = 2*(1-0.5*(1+math.erf(abs(z)/math.sqrt(2))))
    return dict(n_nonzero=n, n_zero=nzero, n_pos=npos, n_neg=nneg,
                W=Wv, W_plus=Wp, p_value=p,
                median_diff=median(diffs), mean_diff=sum(diffs)/len(diffs))

PAIRS = [("x7","none"),("x9","none"),("x10","none"),
         ("x7","x9"),("x7","x10"),("x9","x10")]

def build_rows(mask_x10_k2=False):
    rows = []
    for m in METRICS:
        for a,b in PAIRS:
            diffs, used = [], []
            for s in SETB:
                va = M[s][a].get(m); vb = M[s][b].get(m)
                if mask_x10_k2 and m in ("k2_classified_pct","u2c_reads","c2u_reads","tx_reads"):
                    if a == "x10": va = None
                    if b == "x10": vb = None
                if va is None or vb is None: continue
                diffs.append(va-vb); used.append(s)
            if len(diffs) < 3: continue
            w = wilcoxon(diffs)
            if w is None: continue
            rows.append(dict(metric=m, pair=f"{a}_vs_{b}", n_samples=len(diffs),
                             n_nonzero=w["n_nonzero"], n_zero=w["n_zero"],
                             n_pos=w["n_pos"], n_neg=w["n_neg"],
                             W=w["W"], median_diff=round(w["median_diff"],6),
                             mean_diff=round(w["mean_diff"],6),
                             p_value=w["p_value"], samples=",".join(used),
                             diffs=";".join(f"{s}:{va-vb:.6g}" for s,va,vb in
                                 [(s, M[s][a][m], M[s][b][m]) for s in used])))
    return rows

def holm(rows, idx_list):
    srt = sorted(idx_list, key=lambda i: rows[i]["p_value"])
    m = len(srt); out = {}; prev = 0.0
    for rank, i in enumerate(srt):
        val = (m - rank) * rows[i]["p_value"]
        prev = max(prev, val)
        out[i] = min(prev, 1.0)
    return out

# ===== config A = ext25 との突合（x10 の k2 データを除いた元の 68 検定構成）=====
rows_A = build_rows(mask_x10_k2=True)
holm_full_A = holm(rows_A, list(range(len(rows_A))))
holm_metric_A = {}
for mm in METRICS:
    idx = [i for i, r in enumerate(rows_A) if r["metric"] == mm]
    holm_metric_A.update(holm(rows_A, idx))
PRIM_PAIRS = {"redacted_vs_none","redacted_vs_x7","redacted_vs_GF","redacted_vs_x9","redacted_vs_x10","x7_vs_GF"}
PRIM_METRICS = {"res13_pct","lost_pct","k2_classified_pct","c2u_reads"}
prim_A = [i for i, r in enumerate(rows_A)
          if r["pair"] in PRIM_PAIRS and r["metric"] in PRIM_METRICS]
holm_prim_A = holm(rows_A, prim_A)

ref = {}
for i, l in enumerate(open("work/ext25/out/wilcoxon_setB_results.tsv")):
    if i == 0: continue
    p = l.rstrip("\n").split("\t")
    ref[(p[0], p[1])] = p
n_match = 0; n_mismatch = 0; mismatches = []
for i, r in enumerate(rows_A):
    key = (r["metric"], r["pair"])
    if key not in ref:
        mismatches.append(f"{key}: 参照にない行"); n_mismatch += 1; continue
    q = ref[key]
    checks = [("n_samples", str(r["n_samples"]), q[2]),
              ("W", "%.6g" % r["W"], q[7]),
              ("median_diff", "%.6g" % r["median_diff"], q[8]),
              ("p_value", "%.6g" % r["p_value"], q[10]),
              ("holm_full", "%.6g" % holm_full_A[i], q[11]),
              ("holm_metric", "%.6g" % holm_metric_A[i], q[12]),
              ("holm_prim", ("%.6g" % holm_prim_A[i]) if i in holm_prim_A else "nan", q[13])]
    bad = [f"{c}={mine!r}!={theirs!r}" for c, mine, theirs in checks if mine != theirs]
    if bad:
        n_mismatch += 1; mismatches.append(f"{key}: " + "; ".join(bad))
    else:
        n_match += 1
print(f"REPLICATE_CHECK vs ext25 wilcoxon_setB_results.tsv: matched={n_match} mismatch={n_mismatch} / {len(rows_A)} rows")
for mm2 in mismatches: print("  MISMATCH " + mm2)
print(f"  (参照行数 = {len(ref)}・今回構成行数 = {len(rows_A)})")

# ===== config B = x10 の k2 指標を含む全 83 検定＋ Holm 再計算 =====
rows_B = build_rows(mask_x10_k2=False)
holm_full_B = holm(rows_B, list(range(len(rows_B))))
holm_metric_B = {}
for mm in METRICS:
    idx = [i for i, r in enumerate(rows_B) if r["metric"] == mm]
    holm_metric_B.update(holm(rows_B, idx))
prim_B = [i for i, r in enumerate(rows_B)
          if r["pair"] in PRIM_PAIRS and r["metric"] in PRIM_METRICS
          or (r["pair"] == "redacted_vs_x10" and r["metric"] == "u2c_reads")]
holm_prim_B = holm(rows_B, prim_B)
print(f"CONFIG_B: {len(rows_B)} tests | primary23 family = {len(prim_B)}")

cols = ["metric","pair","n_samples","n_nonzero","n_zero","n_pos","n_neg","W",
        "median_diff","mean_diff","p_value","holm_p_full","holm_p_metric","holm_p_primary",
        "verdict_raw","verdict_full","verdict_metric","verdict_primary","samples","diffs"]
with open(f"{OUT}/wilcoxon_setB_results_31.tsv","w") as f:
    f.write("\t".join(cols)+"\n")
    for i, r in enumerate(rows_B):
        r["holm_p_full"] = holm_full_B[i]
        r["holm_p_metric"] = holm_metric_B[i]
        r["holm_p_primary"] = holm_prim_B[i] if i in holm_prim_B else float("nan")
        r["verdict_raw"] = "sig" if r["p_value"] < 0.05 else "ns"
        r["verdict_full"] = "sig" if holm_full_B[i] < 0.05 else "ns"
        r["verdict_metric"] = "sig" if holm_metric_B[i] < 0.05 else "ns"
        r["verdict_primary"] = ("sig" if holm_prim_B[i] < 0.05 else "ns") if i in holm_prim_B else "-"
    for r in sorted(rows_B, key=lambda r:(r["metric"], r["p_value"])):
        f.write("\t".join((("%.6g"%r[c]) if isinstance(r[c],float) else str(r[c])) for c in cols)+"\n")

print("\n=== x10 群の 3 検定（classified%・c2u・u2c）＋ x7/none（classified%）===")
for i, r in enumerate(rows_B):
    if (r["pair"] == "redacted_vs_x10" and r["metric"] in ("k2_classified_pct","c2u_reads","u2c_reads")) \
       or (r["metric"] == "k2_classified_pct" and r["pair"] in ("redacted_vs_none","redacted_vs_x7","redacted_vs_GF")):
        print(f"{r['metric']}\t{r['pair']}\tn={r['n_nonzero']}\tmed={r['median_diff']:.6g}\tW={r['W']:.6g}\t"
              f"p={r['p_value']:.6g}\tholm_full={holm_full_B[i]:.6g}\tholm_metric={holm_metric_B[i]:.6g}\t"
              f"holm_prim={('%.6g'%holm_prim_B[i]) if i in holm_prim_B else '-'}\t"
              f"prim_verdict={('sig' if (i in holm_prim_B and holm_prim_B[i]<0.05) else 'ns/-')}")
print("\n=== Holm primary23 で有意に残る検定 ===")
for i in sorted(prim_B, key=lambda i: holm_prim_B[i]):
    r = rows_B[i]
    if holm_prim_B[i] < 0.05:
        print(f"{r['metric']}\t{r['pair']}\tmed={r['median_diff']:.6g}\tp={r['p_value']:.6g}\tholm_prim={holm_prim_B[i]:.6g}")
print("\n=== x10 vs none / x7 vs x10 の classified%・c2u（参考）===")
for i, r in enumerate(rows_B):
    if r["metric"] in ("k2_classified_pct","c2u_reads","u2c_reads") and r["pair"] in ("x10_vs_none","x7_vs_x10"):
        print(f"{r['metric']}\t{r['pair']}\tmed={r['median_diff']:.6g}\tp={r['p_value']:.6g}\t"
              f"holm_prim={('%.6g'%holm_prim_B[i]) if i in holm_prim_B else '-'}")
print("BUILD_STATS31_DONE")
