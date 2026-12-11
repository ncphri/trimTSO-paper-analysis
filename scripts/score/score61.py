#!/usr/bin/env python3
# score61.py — ext61 軸③: クリーンリード誤切断率
#   クリーン = 入力（fp）リードに res13 13mer 完全一致窓（run_eb1129 と同一 WIN 42 種）を含まない層。
#   誤切断 = トリム出力で配列が変化した（切られた）リード。名前順は cutadapt/trimTSO とも入力順保持前提、
#   1 行ずつ名前照合して不一致なら rc!=0 で中断（正直記録）。
# 使い方: score61.py <label=Sample:arm> <out_tsv> <in_R1> <in_R2> <out_R1> <out_R2>
import gzip, sys
TSOF = "AAGCAGTGGTATCAACGCAGAGTACATGGG"
def rc(s): return s.translate(str.maketrans("ACGT", "TGCA"))[::-1]
TSOR = rc(TSOF)
WIN = [TSOF[i:i+13] for i in range(21)] + [TSOR[i:i+13] for i in range(21)]

def mate_stats(inp, outp):
    n = clean = clean_trim = trim_all = trim_bp = 0
    with gzip.open(inp, "rt") as fi, gzip.open(outp, "rt") as fo:
        while True:
            h1 = fi.readline()
            if not h1: break
            h2 = fo.readline()
            if h1.split()[0] != h2.split()[0]:
                raise SystemExit(f"NAME_MISMATCH {inp} vs {outp}: {h1.split()[0]} != {h2.split()[0]}")
            s1 = fi.readline().strip(); fi.readline(); fi.readline()
            s2 = fo.readline().strip(); fo.readline(); fo.readline()
            n += 1
            t = (s1 != s2)
            if t:
                trim_all += 1
                trim_bp += len(s1) - len(s2)
            if not any(w in s1 for w in WIN):
                clean += 1
                if t: clean_trim += 1
    return n, clean, clean_trim, trim_all, trim_bp

def main():
    label, outp, i1, i2, o1, o2 = sys.argv[1:7]
    rows = []
    for mate, ip, op in (("R1", i1, o1), ("R2", i2, o2)):
        n, clean, clean_trim, trim_all, trim_bp = mate_stats(ip, op)
        rows.append((label, mate, n, clean, clean_trim, trim_all, trim_bp,
                     round(100.0 * clean_trim / max(clean, 1), 4),
                     round(100.0 * trim_all / max(n, 1), 4)))
    with open(outp, "a") as fo:
        for r in rows:
            fo.write("\t".join(map(str, r)) + "\n")
    print("SCORE61_DONE", label, flush=True)

if __name__ == "__main__":
    main()
