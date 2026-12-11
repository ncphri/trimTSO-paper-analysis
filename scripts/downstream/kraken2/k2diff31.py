#!/usr/bin/env python3
# k2diff31.py — ext25 k2diff25.py のロジック verbatim（ARMS を none/x10 に変更）
# 引数: sample (フルネーム _L001 付き)
# 出力: DIFF <S> <arm> u2c=.. c2u=.. tx=.. deleC=.. delU=.. maplen_ok=..
# 照合 = ext13 のレシピどおり（per-read tsv = readid, C/U, taxid のリード名ベース突合）
import sys, os

S = sys.argv[1]
BASE = 'work/ext31'
ARMS = ['none', 'x10']

def load(arm):
    d = {}
    with open(os.path.join(BASE, 'k2reads', '%s__%s.tsv' % (S, arm))) as fh:
        for line in fh:
            rid, flag, tax = line.rstrip('\n').split('\t')
            d[rid] = (flag, int(tax))
    return d

maps = dict((arm, load(arm)) for arm in ARMS)
none_m = maps['none']
n_none = len(none_m)
for arm in ['x10']:
    m = maps[arm]
    u2c = 0; c2u = 0; tx = 0; deleC = 0; delU = 0
    for rid, (f0, t0) in none_m.items():
        a = m.get(rid)
        if a is None:
            if f0 == 'C':
                deleC += 1
            else:
                delU += 1
        elif f0 == 'U' and a[0] == 'C':
            u2c += 1
        elif f0 == 'C' and a[0] == 'U':
            c2u += 1
        elif f0 == 'C' and a[0] == 'C' and a[1] != t0:
            tx += 1
    tot_del = deleC + delU
    ok = len(m) == n_none - tot_del
    print('DIFF %s %s u2c=%d c2u=%d tx=%d deleC=%d delU=%d maplen_ok=%s' % (
        S, arm, u2c, c2u, tx, deleC, delU, ok), flush=True)
