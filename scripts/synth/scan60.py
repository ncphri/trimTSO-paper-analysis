#!/usr/bin/env python3
# scan60.py — ext60 §1: 実データ 10 サンプルの fp 元リードで
#   (a) R1/R2 長分布（全数・サンプル別＋合算）
#   (b) R2 長分布（併記）
#   (c) ペア単位の insert 推定長分布（構造クラス別にアダプタ塩基を差し引いたゲノム由来長）
# 読み取り = /tmp/tsoreal2/in/<S>_L001_fp_R{1,2}.fastq.gz（参照のみ）
# 書き込み = work/ext19/ のみ
# 分類ロジック = ext15 scan_real.py と同一 MIN=20 窓・同一優先順位
import gzip, collections, sys, json

TSOF = "AAGCAGTGGTATCAACGCAGAGTACATGGG"
TSOR = "CCCATGTACTCTGCGTTGATACCACTGCTT"
MIN = 20
SAMPLES = ['S20260175-T_S1', 'S20260277-N_S1', 'S20260283-T_S7', 'S20260313-T_S37',
           'S20260289-C_S13', 'NC_S96', 'S20260176-F_S2', '20220010_S2',
           '20220011_S3', '20220012_S4']
B = "work/ext60/data"

def head_exact(seq, A):
    kmax = min(len(A), len(seq))
    for k in range(kmax, MIN - 1, -1):
        if seq[:k] in A:
            return k
    return 0

def tail_exact(seq, A):
    kmax = min(len(A), len(seq))
    for k in range(kmax, MIN - 1, -1):
        if seq[-k:] in A:
            return k
    return 0

def head_mm(seq, A):
    k = min(len(A), len(seq))
    if k < MIN: return None
    mm = sum(1 for a, b in zip(seq[:k], A[:k]) if a != b)
    return (k, mm) if 1 <= mm <= 2 else None

def tail_mm(seq, A):
    k = min(len(A), len(seq))
    if k < MIN: return None
    mm = sum(1 for a, b in zip(seq[-k:], A[-k:]) if a != b)
    return (k, mm) if 1 <= mm <= 2 else None

def classify(seq):
    hf = head_exact(seq, TSOF); tf = tail_exact(seq, TSOF)
    hr = head_exact(seq, TSOR); tr = tail_exact(seq, TSOR)
    if hf and tf: return 'D02_type'
    if tf: return 'C08_type'
    if hf and tr: return 'D01_type'
    if hr and tr: return 'C09_type'
    if tr: return 'C07_type'
    if hf: return 'C01_type'
    if hr: return 'C09head_type'
    if head_mm(seq, TSOF): return 'E02_type'
    if tail_mm(seq, TSOR): return 'E03_type'
    return 'none_type'

def adapter_bases(seq, cls):
    """アダプタ由来とみなす塩基数（insert 推定 = len - この値）"""
    n = len(seq)
    a5 = 0
    # 5' 側フルレングス TSO 反復（C01/C05/C06/E01/E02）
    while seq[a5:a5+30] == TSOF:
        a5 += 30
    if a5 == 0:
        if seq[:30] == TSOR:            # C09 型 head
            a5 = 30
        else:
            hm = head_mm(seq, TSOF)
            if hm: a5 = hm[0]           # E02 型（Hamming 窓＝アダプタ扱い）
            else:
                h = head_exact(seq, TSOF)
                if h: a5 = h            # fastp で切れた断片アダプタ
                else:
                    h2 = head_exact(seq, TSOR)
                    if h2: a5 = h2
    a3 = 0
    rest = seq[a5:]
    # 3' 側: TSOR フル（C07/D01/E03）または TSOF 断片 tail（C08/D02 tail）
    if rest[-30:] == TSOR:
        a3 = 30
    elif rest and rest[-30:] != TSOR:
        tm = tail_mm(rest, TSOR)
        if tm: a3 = tm[0]
        else:
            t = tail_exact(rest, TSOR)
            if t: a3 = t
            else:
                t2 = tail_exact(rest, TSOF)
                if t2: a3 = t2
    return min(a5 + a3, n)

# 集計
hist_r1 = collections.defaultdict(collections.Counter)   # sample -> len -> n
hist_r2 = collections.defaultdict(collections.Counter)
hist_ins = collections.defaultdict(collections.Counter)  # sample -> insert_est -> n（mate 合算）
ins_by_cls = collections.defaultdict(collections.Counter)  # cls -> insert_est -> n
cls_n = collections.Counter()
pair_both = collections.Counter()   # (clsR1, clsR2) 上位用
pair_ins_max = collections.defaultdict(collections.Counter)  # sample -> max(est) -> n
lens = {s: [] for s in SAMPLES}

for S in SAMPLES:
    seqs = {}
    for mate in ('R1', 'R2'):
        with gzip.open(f"work/ext60/fp_in/{S}_L001_fp_{mate}.fastq.gz", "rt") as f:
            while True:
                h = f.readline()
                if not h: break
                seq = f.readline().strip(); f.readline(); f.readline()
                n = len(seq)
                cls = classify(seq)
                ad = adapter_bases(seq, cls)
                ins = max(0, n - ad)
                (hist_r1 if mate == 'R1' else hist_r2)[S][n] += 1
                hist_ins[S][ins] += 1
                ins_by_cls[cls][ins] += 1
                cls_n[cls] += 1
                seqs.setdefault(h[1:].split()[0], {})[mate] = (cls, ins)
    for rid, d in seqs.items():
        c1 = d.get('R1', ('-', 0)); c2 = d.get('R2', ('-', 0))
        pair_both[(c1[0], c2[0])] += 1
        pair_ins_max[S][max(c1[1], c2[1])] += 1
    print(f"DONE {S}", flush=True)

# 出力
with open(f"{B}/real_len_hist.tsv", "w") as o:
    o.write("sample\tmate\tlen\tn\n")
    for S in SAMPLES:
        for mate, h in (("R1", hist_r1), ("R2", hist_r2)):
            for L in sorted(h[S]):
                o.write(f"{S}\t{mate}\t{L}\t{h[S][L]}\n")
    for mate, h in (("R1", hist_r1), ("R2", hist_r2)):
        agg = collections.Counter()
        for S in SAMPLES: agg.update(h[S])
        for L in sorted(agg):
            o.write(f"ALL\t{mate}\t{L}\t{agg[L]}\n")
with open(f"{B}/real_insert_hist.tsv", "w") as o:
    o.write("scope\tinsert_est\tn\n")
    for S in SAMPLES:
        for L in sorted(hist_ins[S]):
            o.write(f"{S}\t{L}\t{hist_ins[S][L]}\n")
    agg = collections.Counter()
    for S in SAMPLES: agg.update(hist_ins[S])
    for L in sorted(agg):
        o.write(f"ALL\t{L}\t{agg[L]}\n")
with open(f"{B}/real_insert_by_class.tsv", "w") as o:
    o.write("class\tinsert_est\tn\n")
    for cls in ins_by_cls:
        for L in sorted(ins_by_cls[cls]):
            o.write(f"{cls}\t{L}\t{ins_by_cls[cls][L]}\n")
with open(f"{B}/real_pair_insmax_hist.tsv", "w") as o:
    o.write("scope\tinsert_max\tn\n")
    for S in SAMPLES:
        for L in sorted(pair_ins_max[S]):
            o.write(f"{S}\t{L}\t{pair_ins_max[S][L]}\n")
    agg = collections.Counter()
    for S in SAMPLES: agg.update(pair_ins_max[S])
    for L in sorted(agg):
        o.write(f"ALL\t{L}\t{agg[L]}\n")
with open(f"{B}/real_pair_classpairs.tsv", "w") as o:
    o.write("cls_R1\tcls_R2\tn\n")
    for (a, b), n in pair_both.most_common():
        o.write(f"{a}\t{b}\t{n}\n")
with open(f"{B}/real_class_counts.tsv", "w") as o:
    o.write("class\tn_reads\n")
    for c, n in cls_n.most_common():
        o.write(f"{c}\t{n}\n")
# サマリー（分位点）
def q(counter, p):
    tot = sum(counter.values()); acc = 0
    for L in sorted(counter):
        acc += counter[L]
        if acc >= p * tot: return L
    return -1
summ = []
aggR1 = collections.Counter(); aggR2 = collections.Counter(); aggI = collections.Counter(); aggP = collections.Counter()
for S in SAMPLES:
    aggR1.update(hist_r1[S]); aggR2.update(hist_r2[S]); aggI.update(hist_ins[S]); aggP.update(pair_ins_max[S])
    summ.append((S, sum(hist_r1[S].values()),
                 q(hist_r1[S], .5), q(hist_r1[S], .95), q(hist_r1[S], .99),
                 q(hist_r2[S], .5), q(hist_r2[S], .95),
                 q(hist_ins[S], .5), q(hist_ins[S], .95), q(hist_ins[S], .99),
                 q(pair_ins_max[S], .5), q(pair_ins_max[S], .95)))
with open(f"{B}/real_len_summary.tsv", "w") as o:
    o.write("sample\tn_pairs\tR1_p50\tR1_p95\tR1_p99\tR2_p50\tR2_p95\tins_p50\tins_p95\tins_p99\tinsmax_p50\tinsmax_p95\n")
    for r in summ: o.write("\t".join(map(str, r)) + "\n")
    o.write(f"ALL\t{sum(cls_n.values())//2}\t{q(aggR1,.5)}\t{q(aggR1,.95)}\t{q(aggR1,.99)}\t"
            f"{q(aggR2,.5)}\t{q(aggR2,.95)}\t{q(aggI,.5)}\t{q(aggI,.95)}\t{q(aggI,.99)}\t{q(aggP,.5)}\t{q(aggP,.95)}\n")
print("SCAN19_OK")
