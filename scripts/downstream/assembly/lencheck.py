#!/usr/bin/env python3
# lencheck.py — 代表リードの none 側/ arm 側 R1・R2 長を実渀（機構検証用）
# 入力 = work/ext13/groups/*.tsv（manifest: qid, sample, arm, cls, rid, rlen, none_taxid, arm_taxid）
# 出力 = work/ext13/lencheck.tsv（qid, sample, arm, cls, rid, arm_r1len, arm_r2len,
#        none_r1len, none_r2len, arm_r1seq, arm_r2seq, none_r1seq, none_r2seq）
import os, re, gzip, sys

GROUPS = 'work/ext13/groups'
OUT = 'work/ext13/lencheck.tsv'
reps = {}   # (sample,arm) -> {rid: [cls, qid]}
for fn in sorted(os.listdir(GROUPS)):
    if not fn.endswith('.tsv') or fn.endswith('.blast.tsv'):
        continue
    with open(os.path.join(GROUPS, fn)) as fh:
        next(fh)
        for line in fh:
            p = line.rstrip('\n').split('\t')
            qid, sample, arm, cls, rid = p[0], p[1], p[2], p[3], p[4]
            key = (sample, arm)
            reps.setdefault(key, {})
            reps[key].setdefault(rid, set()).add((cls, qid))

def r1path(sample, arm):
    if arm == 'none':
        return '/tmp/tsoreal2/in/%s_fp_R1.fastq.gz' % sample
    return 'work/ext6/out/%s_%s_R1.fastq.gz' % (sample[:-5], arm)

def r2path(sample, arm):
    if arm == 'none':
        return '/tmp/tsoreal2/in/%s_fp_R2.fastq.gz' % sample
    return 'work/ext6/out/%s_%s_R2.fastq.gz' % (sample[:-5], arm)

out = open(OUT, 'w')
out.write('qid\tsample\tarm\tcls\trid\tarm_r1len\tarm_r2len\tnone_r1len\tnone_r2len\tarm_r1seq\tarm_r2seq\tnone_r1seq\tnone_r2seq\n')
# (sample,arm) ごとに arm fastq を 1 回走査 → rid 長/配列を取得
results = {}
for (sample, arm), rd in sorted(reps.items()):
    info = {}
    for rid in rd:
        info[rid] = ['', '', '', '']
    for side, path in [(0, r1path(sample, arm)), (1, r2path(sample, arm))]:
        with gzip.open(path, 'rt') as fh:
            rid = ''
            for i, line in enumerate(fh):
                j = i % 4
                if j == 0:
                    rid = line[1:].split()[0]
                elif j == 1:
                    if rid in info:
                        sq = line.strip()
                        info[rid][side] = str(len(sq))
                        info[rid][side + 2] = sq
    results[(sample, arm)] = info

# none 側をサンプルごとに 1 回走査（全 arm の rep リードを含む）
none_results = {}
for sample in sorted(set(s for (s, a) in reps.keys())):
    allids = set()
    for (s, a), rd in reps.items():
        if s == sample:
            allids.update(rd.keys())
    info = {}
    for rid in allids:
        info[rid] = ['', '', '', '']
    for side, path in [(0, r1path(sample, 'none')), (1, r2path(sample, 'none'))]:
        with gzip.open(path, 'rt') as fh:
            rid = ''
            for i, line in enumerate(fh):
                j = i % 4
                if j == 0:
                    rid = line[1:].split()[0]
                elif j == 1:
                    if rid in info:
                        sq = line.strip()
                        info[rid][side] = str(len(sq))
                        info[rid][side + 2] = sq
    none_results[sample] = info

for (sample, arm), rd in sorted(reps.items()):
    ainfo = results.get((sample, arm), {})
    ninfo = none_results.get(sample, {})
    for rid, clss in rd.items():
        for cls, qid in clss:
            a = ainfo.get(rid, ['', '', '', ''])
            n = ninfo.get(rid, ['', '', '', ''])
            out.write('\t'.join([qid, sample, arm, cls, rid, a[0], a[1], n[0], n[1],
                                 a[2], a[3], n[2], n[3]]) + '\n')
out.close()
print('LENCHK done rows=%d' % sum(len(v) for v in reps.values()), file=sys.stderr)
