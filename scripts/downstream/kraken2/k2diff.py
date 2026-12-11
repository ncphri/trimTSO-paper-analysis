#!/usr/bin/env python3
# k2diff.py — サンプル単位: none vs x7 の分類変化集合抽出＋代表リード選定＋FASTA 抽出
# 引数: sample (例: 20220010_S2_L001)
# 変化クラス:
#   u2c  = none で U → アームで C（unassigned→classified）
#   c2u  = none で C → アームで U（classified→unassigned・分類が下がった側）
#   tx   = 双方 C で taxid 異なる（分類が変化した側）
#   deleC = none で C → アームに存在しない（トリムで削除・消失側）
#   delU = none で U → アームに存在しない（トリムで削除）
# 代表選定 = 各 (アーム, クラス) ごとに R1 長降順 top5・FASTA は work/ext13/reps/ に
# R1 < 60bp の場合は R2 配列も追加（タグ R2）
import sys, os, gzip

S = sys.argv[1]
BASE = 'work/ext13'
NB = S[:-len('_L001')]
ARMS = ['none', 'x7']
IN_NONE = '/tmp/tsoreal2/in/%s_fp_R1.fastq.gz' % S
CLASS_ORDER = ['u2c', 'c2u', 'tx', 'deleC', 'delU']


def r1path(arm):
    if arm == 'none':
        return IN_NONE
    return 'work/ext6/out/%s_%s_R1.fastq.gz' % (NB, arm)


def r2path(arm):
    if arm == 'none':
        return '/tmp/tsoreal2/in/%s_fp_R2.fastq.gz' % S
    return 'work/ext6/out/%s_%s_R2.fastq.gz' % (NB, arm)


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

# --- 変化クラス集合 ---
rset = {}
for arm in ['x7']:
    m = maps[arm]
    u2c = set(); c2u = set(); tx = set(); deleC = set(); delU = set()
    for rid, (f0, t0) in none_m.items():
        a = m.get(rid)
        if a is None:
            if f0 == 'C':
                deleC.add(rid)
            else:
                delU.add(rid)
        elif f0 == 'U' and a[0] == 'C':
            u2c.add(rid)
        elif f0 == 'C' and a[0] == 'U':
            c2u.add(rid)
        elif f0 == 'C' and a[0] == 'C' and a[1] != t0:
            tx.add(rid)
    rset[arm] = {'u2c': u2c, 'c2u': c2u, 'tx': tx, 'deleC': deleC, 'delU': delU}
    tot_del = len(deleC) + len(delU)
    ok = len(m) == n_none - tot_del
    print('DIFF %s %s u2c=%d c2u=%d tx=%d deleC=%d delU=%d maplen_ok=%s' % (
        S, arm, len(u2c), len(c2u), len(tx), len(deleC), len(delU), ok), flush=True)
    # full list を gz tsv に保存（クラス列はカンマ区切り）
    with gzip.open(os.path.join(BASE, 'diffs', '%s__%s.tsv.gz' % (S, arm)), 'wt') as fh:
        fh.write('rid\tclasses\tnone_taxid\tarm_taxid\n')
        ids = set()
        for c in CLASS_ORDER:
            ids.update(rset[arm][c])
        for rid in sorted(ids):
            cls = ','.join(c for c in CLASS_ORDER if rid in rset[arm][c])
            fh.write('%s\t%s\t%d\t%d\n' % (rid, cls, none_m[rid][1], m[rid][1] if rid in m else -1))

# --- 配列抽出（候補リードのみ・arm 側 R1 から。dele は arm に無いので none 側から）---
cand = {}
seqmap = {}
for arm in ['x7'] + ['none']:
    ids = set()
    if arm == 'none':
        for a2 in ['x7']:
            ids.update(rset[a2]['deleC'])
            ids.update(rset[a2]['delU'])
    else:
        for c in CLASS_ORDER:
            ids.update(rset[arm][c])
    if not ids:
        continue
    info = dict((rid, ['', 0, '']) for rid in ids)
    with gzip.open(r1path(arm), 'rt') as fh:
        rid = ''
        for i, line in enumerate(fh):
            j = i % 4
            if j == 0:
                rid = line[1:].split()[0]
            elif j == 1:
                if rid in info:
                    sq = line.strip()
                    info[rid][0] = sq
                    info[rid][1] = len(sq)
    # R2 は R1<60bp の候補のみ
    need = set(rid for rid in ids if info[rid][1] and info[rid][1] < 60)
    if need:
        with gzip.open(r2path(arm), 'rt') as fh:
            rid = ''
            for i, line in enumerate(fh):
                j = i % 4
                if j == 0:
                    rid = line[1:].split()[0]
                elif j == 1:
                    if rid in need:
                        info[rid][2] = line.strip()
    seqmap[arm] = info

# --- 代表選定＋FASTA ---
os.makedirs(os.path.join(BASE, 'reps'), exist_ok=True)
for arm in ['x7']:
    m = maps[arm]
    for cls in ['u2c', 'c2u', 'tx']:
        ids = rset[arm][cls]
        order = sorted(ids, key=lambda rid: -seqmap[arm][rid][1])[:5]
        with open(os.path.join(BASE, 'reps', '%s__%s__%s.fa' % (S, arm, cls)), 'w') as fh:
            for rid in order:
                t0 = none_m[rid][1]
                t1 = m[rid][1]
                sq, ln, sq2 = seqmap[arm][rid]
                fh.write('>%s|%s|%s|%s len=%d none_taxid=%d arm_taxid=%d r1\n%s\n' % (
                    S, arm, cls, rid, ln, t0, t1, sq))
                if sq2:
                    fh.write('>%s|%s|%s|%s len=%d none_taxid=%d arm_taxid=%d r2\n%s\n' % (
                        S, arm, cls, rid, len(sq2), t0, t1, sq2))
# deleC の代表（配列は none 側）
for arm in ['x7']:
    ids = rset[arm]['deleC']
    order = sorted(ids, key=lambda rid: -seqmap['none'][rid][1])[:5]
    with open(os.path.join(BASE, 'reps', '%s__%s__deleC.fa' % (S, arm)), 'w') as fh:
        for rid in order:
            t0 = none_m[rid][1]
            sq, ln, sq2 = seqmap['none'][rid]
            fh.write('>%s|%s|deleC|%s len=%d none_taxid=%d arm_taxid=absent r1\n%s\n' % (
                S, arm, rid, ln, t0, sq))
print('REPS %s done' % S, flush=True)
