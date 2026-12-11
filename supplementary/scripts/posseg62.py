#!/usr/bin/env python3
# posseg62.py — ext62 ③④: 実データ none 臂で型分類し、結合部のゲノム側セグメントを抽出
#   分類ロジック = posclass62.py（= ext53 posclass53 の GK 除去版・59 記録）と同一。
#   at_5p 系（p5_prediv=A / p5_suf=B / p5_full=D5_full）: ゲノム側 = read[te:]（5p）
#   at_3p 系（p3_suf=C_suf / p3_sufdiv / p3_pre=C_pre / p3_full=D3_full）: ゲノム側 = read[:ts]（3p）
# 用法: python3 posseg62.py ALL_TSV SEGDIR OUT_FA_DIR LIB=PATH [LIB=PATH ...]
#   各 LIB=PATH はペアの片側（R1 群 / R2 群を呼び出し側で 2 回実行可）
import gzip, sys, math, collections
TSOF = "AAGCAGTGGTATCAACGCAGAGTACATGGG"
def rc(s): return s[::-1].translate(str.maketrans("ACGT", "TGCA"))
TSOR = rc(TSOF)
ADAPS = (TSOF, TSOR)
EDGE = 3
CAP = 30000          # 型×ライブラリー別の保持上限（all.tsv は全件）
TARGET = 20000       # 型別の bwa 提出サブセット目標

def hits(read):
    out = []
    for A in ADAPS:
        for i in range(18):
            w = A[i:i+13]
            st = 0
            while True:
                p = read.find(w, st)
                if p < 0: break
                out.append((p, A, i)); st = p + 1
    return out

def classify(p, A, i, read):
    L = len(read)
    t = 13
    while i + t < 30 and p + t < L and read[p+t] == A[i+t]: t += 1
    u = 0
    while i - u > 0 and p - u > 0 and read[p-u-1] == A[i-u-1]: u += 1
    ts, te, a0, a1 = p - u, p + t, i - u, i + t
    if ts <= EDGE:
        sub = "full" if (a0 == 0 and a1 == 30) else ("suf" if a0 > 0 else ("prediv" if a1 < 30 else "other"))
        return "at_5p", ts, te, a0, a1, "p5_" + sub
    if te >= L - EDGE:
        if a0 == 0 and a1 == 30: sub = "full"
        elif a1 == 30: sub = "suf"
        elif a0 == 0: sub = "pre"
        else: sub = "sufdiv"
        return "at_3p", ts, te, a0, a1, "p3_" + sub
    return None, None, None, None, None, None

allp, segdir, fadir = sys.argv[1:4]
runs = [a.split("=", 1) for a in sys.argv[4:]]
kept = collections.defaultdict(list)   # type -> [(lib, mate, idx, orient, seg)]
fa_all = collections.defaultdict(list) # type -> all seg lens (for stride decision)
cnt = collections.Counter()
fo = open(allp, "a")
for lib, path in runs:
    mate = "R2" if path.endswith("_R2.fastq.gz") else "R1"
    with gzip.open(path, "rt") as f:
        idx = 0
        while True:
            h = f.readline()
            if not h: break
            s = f.readline().strip(); f.readline(); f.readline()
            idx += 1
            L = len(s)
            if L < 13: continue
            hh = hits(s)
            if not hh: continue
            hh.sort()
            reg, ts, te, a0, a1, typ = classify(hh[0][0], hh[0][1], hh[0][2], s)
            if typ is None: continue
            if reg == "at_5p": orient, seg = "5p", s[te:]
            else: orient, seg = "3p", s[:ts]
            fo.write("\t".join(map(str, [lib, mate, idx, typ, ts, te, a0, a1, L, len(seg)])) + "\n")
            cnt[typ] += 1
            if len(seg) >= 30 and len(kept[typ]) < CAP * len(runs):
                kept[typ].append((lib, mate, idx, orient, seg))
fo.close()
print("posseg62 counts:", dict(cnt), flush=True)
for typ, lst in kept.items():
    stride = max(1, math.ceil(len(lst) / TARGET))
    outp = f"{fadir}/seg62_{typ}.fa"
    with open(outp, "w") as fw:
        for j, (lib, mate, idx, orient, seg) in enumerate(lst):
            if j % stride: continue
            fw.write(f">{typ}|{lib}|{mate}|{idx}|{orient}|{len(lst)}\n{seg}\n")
    print(f"{typ}: total={cnt[typ]} segpool={len(lst)} stride={stride} -> {outp}", flush=True)
print("POSSEG62_DONE", flush=True)
