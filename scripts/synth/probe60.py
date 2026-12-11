#!/usr/bin/env python3
# probe60.py — B 型 over イベントの実例を直接見る（truth col8・入力リード・redacted 出力）
import gzip
B = "work/ext60"
truth = {}
for ln in open(f"{B}/poolJ/truth_poolJ.tsv"):
    p = ln.rstrip("\n").split("\t")
    if p[1] == "B_p5_suf" and int(p[3]) == 1:
        truth[p[0].rsplit("/", 1)[0]] = p[7]
E = {}
with gzip.open(f"{B}/trims/poolJ/SYN_poolJ_redacted_R1.fastq.gz", "rt") as f:
    while True:
        h = f.readline()
        if not h: break
        s = f.readline().strip(); f.readline(); f.readline()
        E[h[1:].split()[0].rsplit("/", 1)[0]] = s
IN = {}
with gzip.open(f"{B}/poolJ/SYN_poolJ_R1.fastq.gz", "rt") as f:
    while True:
        h = f.readline()
        if not h: break
        s = f.readline().strip(); f.readline(); f.readline()
        IN[h[1:].split()[0].rsplit("/", 1)[0]] = s
TSOF = "AAGCAGTGGTATCAACGCAGAGTACATGGG"
n = 0
for rid, ins in truth.items():
    s = E.get(rid)
    if s is None or s == ins or not (len(s) < len(ins) and ins.endswith(s)): continue
    k = len(ins) - len(s)
    n += 1
    if n <= 6:
        print(f"rid={rid} k={k}")
        print(f"  input R1 : {IN[rid][:60]}...")
        print(f"  ins(期待出力)先頭: {ins[:40]}...")
        print(f"  redacted 出力先頭: {s[:40]}...  redacted が切った分: {len(IN[rid]) - len(s)}")
        print(f"  eaten = ins[:k] = {ins[:k]}  eaten は TAIL 前方? {TSOF[25:].startswith(ins[:k])}")
print("over events (a0=1):", n)
