#!/usr/bin/env python3
# agg72.py — dec_our/dec_RLB TSV → 3 指標 × arm 表（read 加重・両 mate）＋ 比計算＋ window verbatim 突合
import sys, glob, os, collections

def load(path):
    rows = []
    for line in open(path):
        if line.startswith("#") or line.startswith("sample\t") or line.startswith("LOST") or not line.strip():
            continue
        p = line.rstrip("\n").split("\t")
        if len(p) < 9: continue
        rows.append(dict(sample=p[0], arm=p[1], mate=p[2], n=int(p[3]), zero=int(p[4]),
                         res=float(p[5]), e13=float(p[6]), sh=float(p[7]), shonly=float(p[8])))
    return rows

def agg(rows, sel_arm=None):
    N = E = S = SO = Z = 0
    for r in rows:
        if sel_arm and r["arm"] != sel_arm: continue
        if r["mate"] == "MISSING": continue
        n = r["n"]; N += n; Z += r["zero"]
        m = max(n, 1)
        E += r["e13"] / 100.0 * m; S += r["sh"] / 100.0 * m; SO += r["shonly"] / 100.0 * m
    if N == 0: return None
    return dict(N=N, zero=100.0*Z/N, res=100.0*(E+SO)/N, e13=100.0*E/N, sh=100.0*S/N, shonly=100.0*SO/N)

score_dir = sys.argv[1]
out = sys.argv[2] if len(sys.argv) > 2 else "/dev/stdout"
w = open(out, "w") if out != "/dev/stdout" else sys.stdout

w.write("window\tgroup\tsample\tbasis\tarm\tNreads\tzero%\twindow_res%\texact13%\tshort1012%\tshortonly%\n")
for fam, tag in (("dec_our", "ourwin"), ("dec_RLB", "RLBwin")):
    for fp in sorted(glob.glob(os.path.join(score_dir, fam + "_*.tsv"))):
        s = os.path.basename(fp)[len(fam)+1:-4]
        f = fp
        rows = load(f)
        basis = "sub1m" if s.endswith("_sub1m") else ("full" if s.startswith(("EXT", "INT", "NEG")) else "?")
        grp = ("internal" if s.startswith("INT") else "neg_ctrl_230327" if s.startswith("NEG23") else "external")
        arms = []
        for r in rows:
            if r["arm"] not in arms and r["mate"] != "MISSING": arms.append(r["arm"])
        for a in arms:
            d = agg(rows, a)
            if d: w.write(f"{tag}\t{grp}\t{s}\t{basis}\t{a}\t{d['N']}\t{d['zero']:.3f}\t{d['res']:.4f}\t{d['e13']:.4f}\t{d['sh']:.4f}\t{d['shonly']:.4f}\n")
w.flush()
