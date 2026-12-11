#!/usr/bin/env python3
# kmerscan59.py — ext59 独立基準①: 末端 k4〜k8 のアダプター部分文字列一致率
#   対象 = 任意 fastq.gz（trimTSO 出力・none(fp入力)・TSO非含有対照）。
#   k ∈ {4..8}: リードの先頭 k / 末尾 k が TSOF30∪TSOR30 の k-mer 集合に一致するか
#   （PRIMER_FWD25=TSOF[:25]・PRR25=rc(TSOF[:25])=TSOR[5:30] は部分文字列として内包）
# 使い方: kmerscan59.py <label> <out_tsv> <mate1|R1|R2...>  （1呼出=1ライブラリー、 mates 引数可）
import gzip, sys, collections
from multiprocessing import Pool
TSOF = "AAGCAGTGGTATCAACGCAGAGTACATGGG"
def rc(s): return s[::-1].translate(str.maketrans("ACGT", "TGCA"))
TSOR = rc(TSOF)
KS = {k: {A[i:i+k].encode() for A in (TSOF, TSOR) for i in range(len(A)-k+1)} for k in (4,5,6,7,8)}
KSIZE = {k: len(v) for k, v in KS.items()}

def chunk_worker(args):
    path, idx, nchunk = args
    cnt = {k: [0,0,0,0] for k in KS}  # k -> [n, hit5, hit3, hitE]
    with gzip.open(path, "rb") as f:
        j = -1
        while True:
            h = f.readline()
            if not h: break
            s = f.readline().strip(); f.readline(); f.readline()
            j += 1
            if j % nchunk != idx: continue
            L = len(s)
            for k in KS:
                if L < k: continue
                c = cnt[k]; c[0] += 1
                a = s[:k] in KS[k]; b = s[-k:] in KS[k]
                if a: c[1] += 1
                if b: c[2] += 1
                if a or b: c[3] += 1
    return cnt

def file_chunks(path, nproc=12):
    return [(path, i, nproc) for i in range(nproc)]

def main():
    label, outp = sys.argv[1], sys.argv[2]
    mates = []
    for a in sys.argv[3:]:
        m, pth = a.split("=", 1); mates.append((m, pth))
    rows = []
    for mate, path in mates:
        jobs = file_chunks(path)
        agg = {k: [0,0,0,0] for k in KS}
        with Pool(12) as pool:
            for cnt in pool.imap_unordered(chunk_worker, jobs):
                for k in KS:
                    for j in range(4): agg[k][j] += cnt[k][j]
        for k in sorted(KS):
            n, h5, h3, he = agg[k]
            rnd = min(1.0, 2*KSIZE[k]/(4**k))
            rows.append((label, mate, k, n, h5, h3, he,
                         round(he/n*100, 4) if n else 0.0,
                         round(rnd*100, 4)))
    with open(outp, "a") as fo:
        for r in rows:
            fo.write("\t".join(map(str, r)) + "\n")
    print("KMERSCAN_DONE", label, flush=True)

if __name__ == "__main__":
    main()
