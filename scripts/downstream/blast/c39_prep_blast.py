#!/usr/bin/env python3
# c39_prep_blast.py — x11 trim fastq → fasta（readid_R1/_R2・prep22/c32 と同一フォーマット）
#                    ＋ ext22 と同一 sample set でサンプル fasta 抽出（sample22.py と同一抽出ロジック）
import gzip, os
B = "work/ext39"
B22 = "work/ext22"
for pool in ("poolA", "poolB"):
    for mate in ("R1", "R2"):
        fq = f"{B}/trim/{pool}_x11_{mate}.fastq.gz"
        fa = f"{B}/fa/{pool}_x11_{mate}.fa"
        n = 0
        with gzip.open(fq, "rt") as i, open(fa, "w") as o:
            while True:
                h = i.readline()
                if not h:
                    break
                s = i.readline().strip(); i.readline(); i.readline()
                rid = h[1:].split()[0]
                o.write(f">{rid}_{mate}\n{s}\n"); n += 1
        print(pool, mate, n, flush=True)
    sel = set(l.strip() for l in open(f"{B22}/out/sample_{pool}.txt") if l.strip())
    n = 0
    dst = f"{B}/fa/{pool}_x11_samp.fa"
    with open(dst, "w") as o:
        for mate in ("R1", "R2"):
            keep = False
            for ln in open(f"{B}/fa/{pool}_x11_{mate}.fa"):
                if ln.startswith(">"):
                    rid = ln[1:].strip()[:-3]
                    keep = rid in sel
                    if keep:
                        o.write(">" + ln[1:].strip() + "\n")
                        n += 1
                elif keep:
                    o.write(ln)
    print(pool, "x11 sampled reads:", n, "expected <= 2*", len(sel), flush=True)
print("PREP39_OK")
