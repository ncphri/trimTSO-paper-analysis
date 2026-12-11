#!/usr/bin/env python3
# agg61.py — ext61 集計: 3 軸並列表（-O 5..13 + none + trimTSO）
#   軸① res13%（run_eb1129 verbatim）: Set B 10 中央値 ＋ 元 10 加重平均（読み数重み・R1+R2）
#   軸② k4〜k12 末端短残り: hist（k=1..12 完全一致末端）から k>=4 計数 / 総読み数（プール）
#   軸③ クリーンリード誤切断率: misedit61.tsv（res13 非含有層の配列変化率）＋ TSO 非含有 3 ライブラリー
# 使い方: agg61.py <score_all.tsv> <misedit.tsv> <out_dir>
import sys, statistics, collections, os
score_f, mis_f, outd = sys.argv[1:4]
SETB = ["S20260175-T_S1","S20260277-N_S1","S20260283-T_S7","S20260313-T_S37","S20260289-C_S13",
        "NC_S96","S20260176-F_S2","S20260307-N_S31","S20260308-N_S32","S20260321-N_S45"]
ORIG = ["20220010_S2","20220011_S3","20220012_S4","NC_S96","S20260175-T_S1","S20260176-F_S2",
        "S20260277-N_S1","S20260283-T_S7","S20260289-C_S13","S20260313-T_S37"]
NONCONTAIN = {"20220010_S2","20220011_S3","20220012_S4"}
ARMS = ["none"] + [f"O{o}" for o in range(5,14)] + ["trimTSO"]
# res13: (sample,arm) -> [n, res_cnt]; kshort: -> [n, k4_cnt]
res = collections.defaultdict(lambda: [0,0]); ks = collections.defaultdict(lambda: [0,0])
for line in open(score_f):
    p = line.rstrip("\n").split("\t")
    if len(p) < 12 or p[0].startswith("#") or p[0] == "sample" or p[0] == "LOST": continue
    S, arm, mate = p[0], p[1], p[2]
    if mate not in ("R1","R2"): continue
    n = int(p[3]); res13pct = float(p[5])
    h5 = p[10].split(":"); h3 = p[11].split(":")
    k4 = sum(int(x) for x in h5[4:13]) + sum(int(x) for x in h3[4:13])
    res[(S,arm)][0] += n; res[(S,arm)][1] += round(res13pct/100.0*n)
    ks[(S,arm)][0] += n; ks[(S,arm)][1] += k4
mis = {}  # (sample,arm) -> [clean, clean_trim, n, trim_all, trim_bp]
for line in open(mis_f):
    p = line.rstrip("\n").split("\t")
    if len(p) < 9: continue
    S, arm = p[0].split(":"); mate = p[1]
    if mate not in ("R1","R2"): continue
    a = mis.setdefault((S,arm), [0,0,0,0,0])
    a[0] += int(p[3]); a[1] += int(p[4]); a[2] += int(p[2]); a[3] += int(p[5]); a[4] += int(p[6])
def wavg(samples, arm, d):
    N = sum(d[(s,arm)][0] for s in samples); C = sum(d[(s,arm)][1] for s in samples)
    return 100.0*C/N if N else float("nan")
def med(samples, arm, d):
    vals = [100.0*d[(s,arm)][1]/d[(s,arm)][0] for s in samples if d[(s,arm)][0] > 0]
    return statistics.median(vals) if vals else float("nan")
def misagg(samples, arm):
    c = sum(mis.get((s,arm),[0,0])[0] for s in samples); ct = sum(mis.get((s,arm),[0,0,0])[1] for s in samples)
    return 100.0*ct/c if c else float("nan")
rows = []
for arm in ARMS:
    rows.append(dict(arm=arm,
        res13_setB_med=round(med(SETB,arm,res),4), res13_orig10_w=round(wavg(ORIG,arm,res),4),
        kshort_setB=round(wavg(SETB,arm,ks),4), kshort_orig10=round(wavg(ORIG,arm,ks),4),
        mis_setB=round(misagg(SETB,arm),4), mis_orig10=round(misagg(ORIG,arm),4),
        mis_noncontain=round(misagg(sorted(NONCONTAIN),arm),4),
        trimall_noncontain=round(100.0*sum(mis.get((s,arm),[0,0,0,0,0])[3] for s in NONCONTAIN)/max(sum(mis.get((s,arm),[0,0,0,0,0])[2] for s in NONCONTAIN),1),4)))
os.makedirs(outd, exist_ok=True)
cols = ["arm","res13_setB_med","res13_orig10_w","kshort_setB","kshort_orig10","mis_setB","mis_orig10","mis_noncontain","trimall_noncontain"]
with open(os.path.join(outd,"osweep_3axis.tsv"),"w") as f:
    f.write("\t".join(cols)+"\n")
    for r in rows: f.write("\t".join(str(r[c]) for c in cols)+"\n")
with open(os.path.join(outd,"persample_3axis.tsv"),"w") as f:
    f.write("sample\tarm\tn\tres13_pct\tkshort_pct\tclean\tclean_trim\tmis_pct\n")
    for S in SETB+ORIG:
        for arm in ARMS:
            if (S,arm) not in res: continue
            n,rc_ = res[(S,arm)]; _,kc = ks[(S,arm)]
            m = mis.get((S,arm),[0,0,0,0,0])
            f.write(f"{S}\t{arm}\t{n}\t{100.0*rc_/max(n,1):.4f}\t{100.0*kc/max(n,1):.4f}\t{m[0]}\t{m[1]}\t{100.0*m[1]/max(m[0],1):.4f}\n")
print("AGG_DONE", len(rows), "rows")
