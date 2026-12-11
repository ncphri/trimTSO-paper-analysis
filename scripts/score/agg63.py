#!/usr/bin/env python3
# agg63.py — ext63 集計: x10（61 権威）＋ x11（63 実測）＋ none/P の 3 軸並列表
#   軸① res13%: Set B 10 中央値 ＋ 元 10 加重平均（run_eb1129 verbatim・61 と同一定義）
#   軸② k4〜k12 末端短残り: hist k>=4 計数 / 総読み数（プール）
#   軸③ クリーンリード誤切断率: misedit（res13 非含有層の配列変化率）＋ TSO 非含有 3 ライブラリー
#   ＋ lost（LOST 行の pairs/lost を 13 ライブラリー合計）
# 使い方: agg63.py <score63_dir> <misedit63.tsv> <score61_all.tsv> <misedit61.tsv> <out_dir>
import sys, statistics, collections, os, glob
score63_dir, mis63_f, score61_f, mis61_f, outd = sys.argv[1:6]
SETB = ["S20260175-T_S1","S20260277-N_S1","S20260283-T_S7","S20260313-T_S37","S20260289-C_S13",
        "NC_S96","S20260176-F_S2","S20260307-N_S31","S20260308-N_S32","S20260321-N_S45"]
ORIG = ["20220010_S2","20220011_S3","20220012_S4","NC_S96","S20260175-T_S1","S20260176-F_S2",
        "S20260277-N_S1","S20260283-T_S7","S20260289-C_S13","S20260313-T_S37"]
NONCONTAIN = ["20220010_S2","20220011_S3","20220012_S4"]
# 行ラベル -> (score ファイルでの arm 名)
ROWS = [("none","none"),("P（trimTSO）","trimTSO")] + \
       [(f"O{o}（x10）", f"O{o}") for o in range(5,14)] + \
       [(f"x11 O{o}", f"x11O{o}") for o in range(5,14)]
res = collections.defaultdict(lambda: [0,0]); ks = collections.defaultdict(lambda: [0,0])
lost = collections.defaultdict(lambda: [0,0])  # arm -> [pairs, lost]
def eat_score(f):
    for line in open(f):
        p = line.rstrip("\n").split("\t")
        if p[0].startswith("LOST") and len(p) >= 6:
            arm = p[2]
            pairs = int(p[3].split("=")[1]); lz = int(p[4].split("=")[1])
            lost[arm][0] += pairs; lost[arm][1] += lz
            continue
        if len(p) < 12 or p[0].startswith("#") or p[0] == "sample": continue
        S, arm, mate = p[0], p[1], p[2]
        if mate not in ("R1","R2"): continue
        n = int(p[3]); res13pct = float(p[5])
        h5 = p[10].split(":"); h3 = p[11].split(":")
        k4 = sum(int(x) for x in h5[4:13]) + sum(int(x) for x in h3[4:13])
        res[(S,arm)][0] += n; res[(S,arm)][1] += round(res13pct/100.0*n)
        ks[(S,arm)][0] += n; ks[(S,arm)][1] += k4
for f in glob.glob(os.path.join(score63_dir, "score_*.tsv")): eat_score(f)
eat_score(score61_f)
mis = {}
def eat_mis(f):
    for line in open(f):
        p = line.rstrip("\n").split("\t")
        if len(p) < 9: continue
        S, arm = p[0].split(":"); mate = p[1]
        if mate not in ("R1","R2"): continue
        a = mis.setdefault((S,arm), [0,0,0,0,0])
        a[0] += int(p[3]); a[1] += int(p[4]); a[2] += int(p[2]); a[3] += int(p[5]); a[4] += int(p[6])
eat_mis(mis63_f); eat_mis(mis61_f)
def wavg(samples, arm, d):
    N = sum(d[(s,arm)][0] for s in samples); C = sum(d[(s,arm)][1] for s in samples)
    return 100.0*C/N if N else float("nan")
def med(samples, arm, d):
    vals = [100.0*d[(s,arm)][1]/d[(s,arm)][0] for s in samples if d[(s,arm)][0] > 0]
    return statistics.median(vals) if vals else float("nan")
def misagg(samples, arm):
    c = sum(mis.get((s,arm),[0,0])[0] for s in samples); ct = sum(mis.get((s,arm),[0,0,0])[1] for s in samples)
    return 100.0*ct/c if c else float("nan")
def misn(samples, arm):
    c = sum(mis.get((s,arm),[0,0,0])[0] for s in samples); ct = sum(mis.get((s,arm),[0,0,0,0])[1] for s in samples)
    return ct
os.makedirs(outd, exist_ok=True)
cols = ["arm","res13_setB_med","res13_orig10_w","res13_orig10_med","kshort_setB","kshort_orig10",
        "mis_setB","mis_orig10","mis_noncontain","mis_noncontain_n","lost_pairs_13L","lost_13L"]
with open(os.path.join(outd,"x11_3axis_combined.tsv"),"w") as f:
    f.write("\t".join(cols)+"\n")
    for label, arm in ROWS:
        f.write("\t".join(str(x) for x in [label,
            round(med(SETB,arm,res),4), round(wavg(ORIG,arm,res),4), round(med(ORIG,arm,res),4),
            round(wavg(SETB,arm,ks),4), round(wavg(ORIG,arm,ks),4),
            round(misagg(SETB,arm),4) if arm!="none" else 0.0,
            round(misagg(ORIG,arm),4) if arm!="none" else 0.0,
            round(misagg(NONCONTAIN,arm),4) if arm!="none" else 0.0,
            misn(NONCONTAIN,arm) if arm!="none" else 0,
            lost[arm][0], lost[arm][1]])+"\n")
with open(os.path.join(outd,"persample_x11_3axis.tsv"),"w") as f:
    f.write("sample\tarm\tn\tres13_pct\tkshort_pct\tclean\tclean_trim\tmis_pct\n")
    for S in SETB+ORIG:
        for arm in ["x11O%d"%o for o in range(5,14)]:
            if (S,arm) not in res: continue
            n,rc_ = res[(S,arm)]; _,kc = ks[(S,arm)]
            m = mis.get((S,arm),[0,0,0,0,0])
            f.write(f"{S}\t{arm}\t{n}\t{100.0*rc_/max(n,1):.4f}\t{100.0*kc/max(n,1):.4f}\t{m[0]}\t{m[1]}\t{100.0*m[1]/max(m[0],1):.4f}\n")
# k 別内訳（Set B プール・x11 各 O・x10 O5/O13 参照）
khist = collections.defaultdict(lambda: [0]*13)
def eat_hist(f):
    for line in open(f):
        p = line.rstrip("\n").split("\t")
        if len(p) < 12 or p[0].startswith("#") or p[0]=="sample" or p[0].startswith("LOST"): continue
        S, arm, mate = p[0], p[1], p[2]
        if S not in SETB or mate not in ("R1","R2"): continue
        h5 = [int(x) for x in p[10].split(":")]; h3 = [int(x) for x in p[11].split(":")]
        for i in range(13): khist[arm][i] += h5[i] + h3[i]
for f in glob.glob(os.path.join(score63_dir, "score_*.tsv")): eat_hist(f)
eat_hist(score61_f)
with open(os.path.join(outd,"khist_setB.tsv"),"w") as f:
    f.write("arm\t"+"\t".join(f"k{k}" for k in range(1,13))+"\n")
    for arm in ["none"]+[f"O{o}" for o in range(5,14)]+[f"x11O{o}" for o in range(5,14)]+["trimTSO"]:
        if arm not in khist: continue
        f.write(arm+"\t"+"\t".join(str(khist[arm][k]) for k in range(1,13))+"\n")
print("AGG63_DONE")
