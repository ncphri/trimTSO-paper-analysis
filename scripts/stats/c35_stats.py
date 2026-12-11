#!/usr/bin/env python3
# c35_stats.py — ext35 §2: confidence 閾値感度（0 / 0.05 再利用 / 0.1）
#   入力 = work/ext35/k2runs_c{0,0.1}/ <S>_<arm>/kraken2_output.txt（今回実走 60 ラン）
#          ＋ 既存 0.05 値 = ext25 persample_setB_wide.tsv（redacted）＋ ext31 persample_setB_wide31.tsv（none/x10）
#   指標 = per-sample classified% per arm × threshold・arm 中央値・redacted−x10 per-sample 差
#          ＋ Wilcoxon 符号順位両側精密検定（2^n 完全 enumeration・ゼロ差サンプル除外）
#   出力 = work/ext35/out/sens35_*.tsv
import os, statistics, collections

B = 'work/ext35'
OUT = f'{B}/out'
SAMPLES = ('S20260175-T_S1_L001 S20260277-N_S1_L001 S20260283-T_S7_L001 '
           'S20260313-T_S37_L001 S20260289-C_S13_L001 NC_S96_L001 '
           'S20260176-F_S2_L001 S20260307-N_S31_L001 S20260308-N_S32_L001 '
           'S20260321-N_S45_L001').split()
ARMS = ('redacted', 'x10', 'none')
THRESH = ('0', '0.05', '0.1')

def pct(runpath):
    n = c = 0
    with open(runpath) as f:
        for line in f:
            if not line.strip():
                continue
            n += 1
            if line.startswith('C\t'):
                c += 1
    return (100.0 * c / n if n else 0.0), n

res = {conf: {arm: {} for arm in ARMS} for conf in ('0', '0.1')}
nreads = {}
for conf in ('0', '0.1'):
    dd = f'{B}/k2runs_c{conf}'
    for S in SAMPLES:
        for arm in ARMS:
            p = f'{dd}/{S}_{arm}/kraken2_output.txt'
            v, n = pct(p)
            res[conf][arm][S] = v
            nreads[(conf, arm, S)] = n

# 既存 0.05 値（long format・sample 行キー = NB 形式＝ S から _L001 を除去）
c05 = {arm: {} for arm in ARMS}
k2_05 = {}
for path, arms_wanted in (('work/ext25/out/persample_setB_wide.tsv', {'redacted'}),
                          ('work/ext31/out/persample_setB_wide31.tsv', {'none', 'x10', 'redacted'})):
    with open(path) as f:
        hdr = f.readline().rstrip('\n').split('\t')
        ic = hdr.index('k2_classified_pct')
        for line in f:
            p = line.rstrip('\n').split('\t')
            if p[1] in arms_wanted:
                k2_05[(p[0], p[1])] = float(p[ic])

def key(S):
    return S[:-5]  # _L001 = 5 文字

for S in SAMPLES:
    for arm in ARMS:
        k = (key(S), arm)
        if k not in k2_05:
            raise SystemExit(f'COL_MISSING {S} {arm}')
        c05[arm][S] = k2_05[k]

# --- per-sample 表 ---
with open(f'{OUT}/sens35_persample.tsv', 'w') as f:
    f.write('sample\tarm\tpct_c0\tpct_c0.05\tpct_c0.1\tn_pairs\n')
    for S in SAMPLES:
        for arm in ARMS:
            f.write(f'{S}\t{arm}\t{res["0"][arm][S]:.4f}\t{c05[arm][S]:.4f}\t{res["0.1"][arm][S]:.4f}\t{nreads[("0", arm, S)]}\n')

# --- アーム別中央値 ---
with open(f'{OUT}/sens35_medians.tsv', 'w') as f:
    f.write('arm\tmedian_c0\tmedian_c0.05\tmedian_c0.1\n')
    for arm in ARMS:
        f.write(f'{arm}\t{statistics.median([res["0"][arm][S] for S in SAMPLES]):.4f}\t'
                f'{statistics.median([c05[arm][S] for S in SAMPLES]):.4f}\t'
                f'{statistics.median([res["0.1"][arm][S] for S in SAMPLES]):.4f}\n')

# --- Wilcoxon 符号順位両側精密検定（n=10・2^n 完全 enumeration・ゼロ差除外） ---
def wilcoxon(diffs):
    nz = [d for d in diffs if d != 0]
    n = len(nz)
    if n == 0:
        return 0, 0, 1.0, 0.0, 0
    order = sorted(range(n), key=lambda i: abs(nz[i]))
    W = sum(i + 1 for i, oi in enumerate(order) if nz[oi] > 0)  # 正差の順位和
    total = n * (n + 1) // 2
    observed = abs(2 * W - total)
    cnt = 0
    for bits in range(1 << n):
        s = 0
        for i in range(n):
            s += (i + 1) if (bits >> i) & 1 else -(i + 1)
        if abs(s) >= observed:
            cnt += 1
    p = cnt / (1 << n)
    med = statistics.median(nz)
    return n, W, p, med, 10 - n

rows_out = []
with open(f'{OUT}/sens35_wilcoxon.tsv', 'w') as f:
    f.write('comparison\tthreshold\tn_nonzero\tmedian_diff\tW\tp_raw\tsign(+/-/0)\n')
    for cmpA, cmpB in (('redacted', 'x10'), ('redacted', 'none'), ('x10', 'none')):
        for conf in THRESH:
            diffs = []
            for S in SAMPLES:
                a = res[conf][cmpA][S] if conf in ('0', '0.1') else c05[cmpA][S]
                b = res[conf][cmpB][S] if conf in ('0', '0.1') else c05[cmpB][S]
                diffs.append(a - b)
            n, W, p, med, nz0 = wilcoxon(diffs)
            pos = sum(1 for d in diffs if d > 0)
            neg = sum(1 for d in diffs if d < 0)
            f.write(f'{cmpA}_vs_{cmpB}\t{conf}\t{n}\t{med:.4f}\t{W}\t{p:.10f}\t+{pos}/-{neg}/0:{nz0}\n')
            rows_out.append((cmpA, cmpB, conf, med, p, pos, neg, nz0))

# --- per-sample redacted−x10 差表（閾値比較・向きと大きさ） ---
allmed = {}
with open(f'{OUT}/sens35_ex10_diff.tsv', 'w') as f:
    f.write('sample\tE-x10@c0\tE-x10@c0.05\tE-x10@c0.1\n')
    rowsd = []
    for S in SAMPLES:
        d0 = res['0']['redacted'][S] - res['0']['x10'][S]
        d05 = c05['redacted'][S] - c05['x10'][S]
        d1 = res['0.1']['redacted'][S] - res['0.1']['x10'][S]
        rowsd.append((d0, d05, d1))
        f.write(f'{S}\t{d0:.4f}\t{d05:.4f}\t{d1:.4f}\n')
    allmed = [statistics.median([r[i] for r in rowsd]) for i in range(3)]
    f.write(f'MEDIAN_all10\t{allmed[0]:.4f}\t{allmed[1]:.4f}\t{allmed[2]:.4f}\n')

print('rc=0')
for r in rows_out:
    print(r)
