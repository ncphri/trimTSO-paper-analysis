#!/usr/bin/env python3
# end74d.py — ①RLB junction マッチの末端距離分解（tail/head 距離別）②ONT ライゲーションアダプタの
# リード末端存在（basecaller トリム済み与否の直接判定）
# 用法: end74d.py <in.fastq[.gz]> <label>
import gzip, sys
path, label = sys.argv[1], sys.argv[2]
TSOF = "GCTAATCATTGCTTTTTCGTGCGCCGCTTCAACATGGG"
def rc(s): return s.translate(str.maketrans("ACGT", "TGCA"))[::-1]
TSOR = rc(TSOF)
WINS = []
for A in (TSOF, TSOR):
    for j in range(len(A) - 12):
        WINS.append((A[j:j+13], A, j))
# ONT LSK (ligation adapter) 配列（Ligation kit V4 / NW1-LSK3）
ONT5 = "AATGTACTTCGTTCAGTTACGTATTGCT"
ONT3 = rc(ONT5)  # GCAATACGTAACTGAACGAAGTACATT
op = gzip.open if path.endswith(".gz") else open
n = 0
# RLB マッチ クラス（リード別、最長マッチの末端距離）
t0 = 0; t13 = 0; t410 = 0; t1130 = 0; deep = 0; h0 = 0; h13 = 0; h4p = 0
# ONT アダプタ末端
ont5_0 = 0; ont5_13 = 0; ont3_0 = 0; ont3_13 = 0; ont5_int = 0; ont3_int = 0
with op(path, "rt") as fh:
    while True:
        hh = fh.readline()
        if not hh: break
        s = fh.readline().strip(); fh.readline(); fh.readline()
        L = len(s); n += 1
        if L < 13: continue
        bt = 10**9; bh = 10**9; bk = 0
        for w, A, j0 in WINS:
            p = s.find(w)
            while p != -1:
                j = j0; k = 13; li = p
                while j > 0 and li > 0 and s[li-1] == A[j-1]:
                    li -= 1; j -= 1; k += 1
                rj = j + k
                while rj < len(A) and li+k < L and s[li+k] == A[rj]:
                    rj += 1; k += 1
                tail = L - (li + k); head = li
                if head < bh: bh = head
                if tail < bt: bt = tail
                if k > bk: bk = k
                p = s.find(w, p+1)
        if bk:
            if bt == 0: t0 += 1
            elif bt <= 3: t13 += 1
            elif bt <= 10: t410 += 1
            elif bt <= 30: t1130 += 1
            else: deep += 1
            if bh == 0: h0 += 1
            elif bh <= 3: h13 += 1
            else: h4p += 1
        # ONT adapter（先頭/末尾 13-mer 窓＋内部）
        if s.startswith(ONT5[:13]) or s.startswith(ONT3[:13]): ont5_0 += 1
        elif s[:13] in ONT5 or s[:13] in ONT3: pass
        if s.endswith(ONT5[-13:]) or s.endswith(ONT3[-13:]): ont3_0 += 1
        if ONT5[:13] in s[13:] or ONT3[:13] in s[13:]: ont5_int += 1
        if ONT5[-13:] in s[:-13] or ONT3[-13:] in s[:-13]: ont3_int += 1
print("# end74d label=%s file=%s" % (label, path))
print("n_reads\t%d" % n)
print("rlb_tail0\t%d" % t0)
print("rlb_tail1_3\t%d" % t13)
print("rlb_tail4_10\t%d" % t410)
print("rlb_tail11_30\t%d" % t1130)
print("rlb_deep\t%d" % deep)
print("rlb_head0\t%d" % h0)
print("rlb_head1_3\t%d" % h13)
print("rlb_head4plus\t%d" % h4p)
print("ont5p_flush\t%d" % ont5_0)
print("ont3p_flush\t%d" % ont3_0)
print("ont5p_anywhere\t%d" % ont5_int)
print("ont3p_anywhere\t%d" % ont3_int)
