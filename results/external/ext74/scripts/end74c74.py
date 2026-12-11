#!/usr/bin/env python3
# end74b.py — フル窓（TSOF/TSOR の全 13-mer 48 種）で最長アダプタ一致を検出し、
# 位置クラス（末端 vs 内部）＋ 一致長 k をリード別に分解。指標 exact13% と同一母集合。
# 用法: end74b.py <in.fastq[.gz]> <label> > tsv
# 出力:
#   any13_reads : ≥13bp 完全一致（いずれか方向）を持つリード（= exact13 と同定義）
#   term_reads  : 最長一致がリード端（5' 先頭 or 3' 末尾）に接するリード
#   int_reads   : 最長一致が完全内部（両端から ≥1bp 離れている）リード
#   both_reads  : 端一致・内部一致の両方を持つリード
#   term_k14plus: 端一致の最長 k>=14 のリード（= 未トリム末端断片のシグネチャ）
#   int_k14plus : 内部一致の最長 k>=14
#   khist_term / khist_int : 最長一致長のヒスト（13..36）
import gzip, sys
path, label = sys.argv[1], sys.argv[2]
TSOF = sys.argv[3] if len(sys.argv)>3 else "GCTAATCATTGCTTTTTCGTGCGCCGCTTCAACATGGG"
def rc(s): return s.translate(str.maketrans("ACGT", "TGCA"))[::-1]
TSOR = rc(TSOF)
WINS = []  # (seq, orientation str, offset in adapter)
for name, A in (("F", TSOF), ("R", TSOR)):
    for j in range(len(A) - 12):
        WINS.append((A[j:j+13], name, A, j))
op = gzip.open if path.endswith(".gz") else open
n = 0; any13 = 0; term = 0; intr = 0; both = 0
term14 = 0; int14 = 0
kh_t = [0]*24; kh_i = [0]*24
with op(path, "rt") as fh:
    while True:
        h = fh.readline()
        if not h: break
        s = fh.readline().strip(); fh.readline(); fh.readline()
        L = len(s); n += 1
        if L < 13: continue
        best_t = 0; best_i = 0
        for w, name, A, j0 in WINS:
            pos = s.find(w)
            while pos != -1:
                # 左右へ拡張（アダプタ内範囲で）
                j = j0
                k = 13; li = pos
                while j > 0 and li > 0 and s[li-1] == A[j-1]:
                    li -= 1; j -= 1; k += 1
                rj = j + k
                while rj < len(A) and li+k < L and s[li+k] == A[rj]:
                    rj += 1; k += 1
                # 位置クラス: リード座標で [li, li+k)
                touches_end = (li == 0) or (li + k >= L)
                if touches_end:
                    if k > best_t: best_t = k
                else:
                    if k > best_i: best_i = k
                pos = s.find(w, pos + 1)
        if best_t or best_i:
            any13 += 1
            if best_t:
                term += 1; kh_t[min(best_t,36)-13] += 1
                if best_t >= 14: term14 += 1
            if best_i:
                intr += 1; kh_i[min(best_i,36)-13] += 1
                if best_i >= 14: int14 += 1
            if best_t and best_i: both += 1
print("# end74b label=%s file=%s" % (label, path))
print("n_reads\t%d" % n)
print("any13_reads\t%d" % any13)
print("term_reads\t%d" % term)
print("int_reads\t%d" % intr)
print("both_reads\t%d" % both)
print("term_reads_k14plus\t%d" % term14)
print("int_reads_k14plus\t%d" % int14)
print("khist_term_13to36\t" + ":".join(map(str, kh_t)))
print("khist_int_13to36\t" + ":".join(map(str, kh_i)))
