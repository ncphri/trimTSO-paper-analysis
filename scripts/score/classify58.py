#!/usr/bin/env python3
# classify58.py — ext58: trimTSO 超過消失ペア（x10 では保持）の中身分類＋ x10 行方分類。
#   方式 = ext36 記録基準の再実装（lost14.py 本体は .32 /tmp 消失により再構築）:
#   ・アダプタ被覆 = 15mer fuzzy ≤3mm（アダプタ単体＋連結の全 15mer 部分文字列プール）
#   ・クラス 01/02 = 入力ペア両 mate がアダプタのみ（01: 合計長≤60bp=ダイマー級 / 02: それ以上=連結・多重）
#   ・クラス 30 = ゼロ化 mate がアダプタのみ＋他 mate に非アダプタ ≥20bp（部分アダプタ＋実挿入 junction 混在）
#   ・クラス 40 = その他（両 mate 実配列で片方をゼロ化＝危険ケースを含む）
#   ・x10 行方（trimTSO がゼロ化した mate の x10 出力）= <20bp junk / アダプタ被覆(変異アダプタ) /
#     20-40bp グレー / ≥40bp 実挿入候補（全件ダンプ→目視＋blast）
# 書き込み = work/ext58/out/ のみ。
import sys
W = "work/ext58"
TSOF = "AAGCAGTGGTATCAACGCAGAGTACATGGG"
def rc(s): return s.translate(str.maketrans("ACGT", "TGCA"))[::-1]
TSOR = rc(TSOF)
P25 = TSOF[:25]
P25R = rc(P25)
UNITS = [TSOF, TSOR, P25, P25R]
REFS = set(UNITS)
for u in UNITS:
    for v in UNITS:
        REFS.add(u + v)
        for w_ in UNITS:
            REFS.add(u + v + w_)
# 15mer プール（完全一致セット＋バケット）
from collections import defaultdict
POOL15 = set()
for r_ in REFS:
    for i in range(len(r_) - 14):
        POOL15.add(r_[i:i+15])
BUCKET = defaultdict(list)
for p in POOL15:
    for j in range(3):
        BUCKET[(j, p[5*j:5*j+5])].append(p)
# 短部分文字列プール（長さ 4..14・読みが 15 未満のとき用）
SHORT = defaultdict(set)
for r_ in REFS:
    for L in range(4, 15):
        for i in range(len(r_) - L + 1):
            SHORT[L].add(r_[i:i+L])

def ham(a, b): return sum(1 for x, y in zip(a, b) if x != y)

def matched_window(w):
    L = len(w)
    if L < 4: return False
    if L < 15:
        for p in SHORT[L]:
            if ham(w, p) <= 3: return True
        return False
    for j in range(3):
        for p in BUCKET.get((j, w[5*j:5*j+5]), ()):
            if ham(w, p) <= 3: return True
    return False

def coverage(s):
    n = len(s)
    if n == 0: return 1.0
    if n <= 15:
        return 1.0 if matched_window(s) else 0.0
    cov = [False] * n
    for i in range(n - 14):
        if matched_window(s[i:i+15]):
            for k in range(i, i + 15): cov[k] = True
    # 末尾 1..14bp は残りの窓なし（前面窓で既にカバーされる）
    return sum(cov) / n

def adapter_only(s, thr=0.9): return coverage(s) >= thr

# 13mer 完全一致被覆（実挿入候補監査・ext36 手法）
MER13 = set()
for r_ in REFS:
    for i in range(len(r_) - 12):
        MER13.add(r_[i:i+13])
def cov13(s):
    n = len(s)
    if n < 13: return 0.0
    cov = [False] * n
    for i in range(n - 12):
        if s[i:i+13] in MER13:
            for k in range(i, i + 13): cov[k] = True
    return sum(cov) / n

def cov_thr(s, thr): return coverage(s) >= thr

import csv
rows = list(csv.DictReader(open(f"{W}/out/lost58_excess_detail.tsv"), delimiter="\t"))

out_s = open(f"{W}/out/lost58_class_summary.tsv", "w")
out_f = open(f"{W}/out/x10fate58_summary.tsv", "w")
out_d = open(f"{W}/out/lost58_classified_detail.tsv", "w")
cand_fa = open(f"{W}/out/realinsert58_candidates.fa", "w")
cand_list = []
out_d.write("sample\tpair_idx\treadname\tzeroed\tcls\tin_len1\tin_len2\tcov1\tcov2\tzeroed_adapter_only\tkept_in_P\tkept_nonadapter_in_P\tx10_zeroedmate_len\tx10_fate\tx10_partner_len\tx10_partner_cov\n")
from collections import Counter
cls_cnt = Counter(); fate_cnt = Counter(); n_ = 0
danger = 0
zeroed_ao = 0
kept_real_retained = 0
kept_real_total = 0
for r in rows:
    n_ += 1
    z = r["zeroed_mates"]
    i1, i2 = r["in_R1"], r["in_R2"]
    m1, m2 = r["m_R1"], r["m_R2"]
    x1, x2 = r["x10_R1"], r["x10_R2"]
    c1, c2 = coverage(i1), coverage(i2)
    a1, a2 = c1 >= 0.9, c2 >= 0.9
    zi = 0 if "1" in z else 1
    zin, zout_m = (i1, m1) if zi == 0 else (i2, m2)
    kin, km = (i2, m2) if zi == 0 else (i1, m1)  # kept mate (input / trimTSO output)
    zcov = c1 if zi == 0 else c2
    z_ao = zcov >= 0.9
    if z_ao: zeroed_ao += 1
    kcov = coverage(kin)
    kept_real = (len(km) > 0 and kcov < 0.9 and len(km) >= 20)
    if kcov < 0.9 and len(km) >= 20:
        kept_real_total += 1
        if len(km) > 0: kept_real_retained += 1
    # クラス
    if a1 and a2:
        cls = "01" if len(i1) + len(i2) <= 60 else "02"
    elif (a1 and not a2) or (a2 and not a1):
        if z_ao and (len(kin) - int(round(kcov * len(kin)))) >= 20:
            cls = "30"
        else:
            cls = "40"
    else:
        cls = "40"
        danger += 0  # danger は zeroed mate 自身が非アダプタの件数で別途
    if not z_ao:
        danger += 1
    cls_cnt[cls] += 1
    # x10 行方（trimTSO がゼロ化した mate 相当の x10 出力）
    xz = x1 if zi == 0 else x2
    xp = x2 if zi == 0 else x1
    xzc = coverage(xz)
    if len(xz) < 20: fate = "junk_lt20"
    elif xzc >= 0.9: fate = "mut_adapter"
    elif len(xz) <= 40: fate = "gray_20_40"
    else:
        fate = "cand_ge40"
        cand_list.append((r["sample"], r["pair_idx"], r["readname"], "R%d" % (zi + 1), xz))
    fate_cnt[fate] += 1
    out_d.write(f"{r['sample']}\t{r['pair_idx']}\t{r['readname']}\t{z}\t{cls}\t{len(i1)}\t{len(i2)}\t{c1:.3f}\t{c2:.3f}\t{int(z_ao)}\t{len(km)}\t{int(kept_real)}\t{len(xz)}\t{fate}\t{len(xp)}\t{coverage(xp):.3f}\n")
out_d.close()
# summary 出力
with out_s:
    out_s.write("class\tn\tnote\n")
    for k in sorted(cls_cnt): out_s.write(f"{k}\t{cls_cnt[k]}\t01/02=両mateアダプタのみ・30=片アダプタ+実挿入・40=その他(危険含む)\n")
    out_s.write(f"TOTAL\t{n_}\tzeroed_mate_adapter_only={zeroed_ao}/{n_} danger_zeroed_nonadapter={danger}\n")
    out_s.write(f"kept_real_total={kept_real_total} kept_real_retained_in_P={kept_real_retained}\n")
with out_f:
    out_f.write("fate\tn\n")
    for k in sorted(fate_cnt): out_f.write(f"{k}\t{fate_cnt[k]}\n")
for s_, p_, nm_, mate_, seq_ in cand_list:
    cand_fa.write(f">{s_}|{p_}|{nm_}|{mate_}|cov13={cov13(seq_):.2f}\n{seq_}\n")
cand_fa.close()
# 感度分析: アダプタ判定閾値 0.8 / 1.0
sens = {}
for thr in (0.8, 0.9, 1.0):
    a_o = sum(1 for r in rows if coverage(r["in_R1"]) >= thr and coverage(r["in_R2"]) >= thr)
    z_ao_ = sum(1 for r in rows if coverage(r["in_R1"] if "1" in r["zeroed_mates"] else r["in_R2"]) >= thr)
    sens[thr] = (a_o, z_ao_)
print("N_EXCESS", n_, "CLASSES", dict(cls_cnt), "FATE", dict(fate_cnt))
print("zeroed_adapter_only", zeroed_ao, "danger", danger)
print("kept_real_total", kept_real_total, "kept_real_retained_in_P", kept_real_retained)
print("SENS", sens)
print("CANDIDATES", len(cand_list))
print("CLASSIFY58_DONE")
