#!/usr/bin/env python3
# end74.py — リード別: RLB TSO 13-mer 窓（fwd=paperRLBtso[:13] / rc=paperRLBtsorc[:13]）の
# 出現位置クラス（末端 vs 内部）＋ 出現点でのアダプタ可視長 k（13..36）の分布
# 用法: end74.py <in.fastq[.gz]> <label> > tsv
# 定義:
#   end : 窓が 5' 端（i==0）または 3' 端（i+13>=L）に出現（= 末端断片アダプタ）
#   int : 0 < i かつ i+13 < L（= リード途中の内部 junction）
#   maxk: その出現点から前方にアダプタ本体と一致が伸びる最大長（13..36）
#         k>=14 = 完全 13-mer 超の更长一致（トリム済み元データでは末端で 0 のはず）
import gzip, sys
path, label = sys.argv[1], sys.argv[2]
AF = "GCTAATCATTGCTTTTTCGTGCGCCGCTTCAACATGGG"   # paperRLBtso (36)
AR = "CCCATGTTGAAGCGGCGCACGAAAAAGCAATGATTAGC"   # paperRLBtsorc (36)
op = gzip.open if path.endswith(".gz") else open
n = 0; lt13 = 0; lt50 = 0; lt100 = 0
any13 = 0; any_end = 0; any_int = 0
end_ge14 = 0; int_ge14 = 0
kh_end = [0]*24; kh_int = [0]*24   # index k-13 (k=13..36)
with op(path, "rt") as fh:
    while True:
        h = fh.readline()
        if not h: break
        s = fh.readline().strip(); fh.readline(); fh.readline()
        L = len(s); n += 1
        if L < 13: lt13 += 1; continue
        if L < 50: lt50 += 1
        if L < 100: lt100 += 1
        has = hasE = hasI = False
        e14 = i14 = False
        for ad in (AF, AR):
            win = ad[:13]
            pos = s.find(win)
            while pos != -1:
                has = True
                k = 13
                while k < 36 and pos+k < L and s[pos+k] == ad[k]: k += 1
                if pos == 0 or pos+13 >= L:
                    hasE = True
                    kh_end[k-13] += 1
                    if k >= 14: e14 = True
                else:
                    hasI = True
                    kh_int[k-13] += 1
                    if k >= 14: i14 = True
                pos = s.find(win, pos+1)
        if has: any13 += 1
        if hasE:
            any_end += 1
            if e14: end_ge14 += 1
        if hasI:
            any_int += 1
            if i14: int_ge14 += 1
print("# end74 label=%s file=%s" % (label, path))
print("n_reads\t%d" % n)
print("len_lt13\t%d" % lt13)
print("len_lt50\t%d" % lt50)
print("len_lt100\t%d" % lt100)
print("any13_reads\t%d" % any13)
print("end_reads\t%d" % any_end)
print("int_reads\t%d" % any_int)
print("end_reads_k14plus\t%d" % end_ge14)
print("int_reads_k14plus\t%d" % int_ge14)
print("khist_end_13to36\t" + ":".join(str(x) for x in kh_end))
print("khist_int_13to36\t" + ":".join(str(x) for x in kh_int))
print("occ_end_total\t%d" % sum(kh_end))
print("occ_int_total\t%d" % sum(kh_int))
