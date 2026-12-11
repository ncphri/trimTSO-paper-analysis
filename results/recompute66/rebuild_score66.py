#!/usr/bin/env python3
# rebuild_score66.py — drv66_score.sh の run() 内リダイレクトが優先され score/eb1129_*.tsv が空になったため、
#   logs/score.log からサンプル別 eb1129 出力（# sample= で始まるブロック）を復元する。
#   正直記録: 実装上のリダイレクト不具合と復元手順。データ自体は run_eb1129 verbatim の stdout。
import re, os
W = "work/ext66"
log = open(f"{W}/logs/score.log").read().splitlines()
cur = None; buf = []
def flush():
    global cur, buf
    if cur and buf:
        with open(f"{W}/score/eb1129_{cur}.tsv", "w") as fo:
            fo.write("\n".join(buf) + "\n")
        nlost = sum(1 for l in buf if l.startswith("LOST"))
        print(f"REBUILT {cur}: lines={len(buf)} LOST={nlost}")
    cur = None; buf = []
for l in log:
    m = re.match(r"^# sample=(\S+)$", l)
    if m:
        flush()
        cur = m.group(1); buf = [l]
        continue
    if cur is not None:
        if l.startswith("[20"):
            flush(); continue
        buf.append(l)
flush()
import glob
files = sorted(glob.glob(f"{W}/score/eb1129_*.tsv"))
print("FILES:", len(files))
for f in files:
    txt = open(f).read()
    s = os.path.basename(f)[len("eb1129_"):-4]
    arms = set()
    for l in txt.splitlines():
        p = l.split("\t")
        if len(p) > 2 and p[0] == s and p[1] in ("none","trimTSO","redacted","x10"): arms.add(p[1])
        if p[0] == "LOST": arms.add(p[2])
    print(s, "arms=", sorted(arms), "lost_lines=", sum(1 for l in txt.splitlines() if l.startswith("LOST")))
print("REBUILD_DONE")
