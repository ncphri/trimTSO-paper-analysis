#!/usr/bin/env python3
# shuffle62.py — ②偶然一致率: 実データ fp リードの塩基をリード内でシャッフル（seed 固定）
# 用法: python3 shuffle62.py OUT_R1 OUT_R2 SEED R1a R2a [R1b R2b ...]
import gzip, random, sys
out1, out2, seed = sys.argv[1], sys.argv[2], int(sys.argv[3])
paths = sys.argv[4:]
rng = random.Random(seed)
n = 0
with gzip.open(out1, "wt") as f1, gzip.open(out2, "wt") as f2:
    for k, path in enumerate(paths):
        fo = f2 if k % 2 else f1
        with gzip.open(path, "rt") as f:
            while True:
                h = f.readline()
                if not h: break
                s = f.readline().rstrip("\n"); q = f.readline(); c = f.readline()
                l = list(s); rng.shuffle(l)
                fo.write(h + "".join(l) + "\n" + q + c)
                n += 1
        print(f"shuffled {path} cum={n}", flush=True)
print("SHUFFLE62_DONE", n)
