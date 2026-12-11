#!/usr/bin/env python3
# assemble_groups.py — reps ファイル（120 個）から 9 グループ（arm×cls）の fasta＋manifest を作成
# 出力 = work/ext13/groups/<ARM>__<CLS>.fa ＋ <ARM>__<CLS>.tsv（manifest）
import os, re, sys

REPS = 'work/ext13/reps_local'
OUT = 'work/ext13/groups'
os.makedirs(OUT, exist_ok=True)
groups = {}
for fn in sorted(os.listdir(REPS)):
    m = re.match(r'(.+?)__(x7)__(u2c|c2u|tx|deleC)\.fa$', fn)
    if not m:
        continue
    sample, arm, cls = m.groups()
    rec = None
    for line in open(os.path.join(REPS, fn)):
        line = line.rstrip('\n')
        if line.startswith('>'):
            rec = line[1:]
        elif rec is not None and line:
            h = rec.split(' ')
            qid = h[0]  # S|ARM|cls|RID
            kv = dict(kv.split('=') for kv in h[1:] if '=' in kv)
            seq = line
            groups.setdefault((arm, cls), []).append(
                (qid, seq, int(kv.get('len', 0)), int(kv.get('none_taxid', -1)), kv.get('arm_taxid', '?'), sample))
            rec = None

CAP = 40
for (arm, cls), items in sorted(groups.items()):
    items.sort(key=lambda t: -t[2])
    items = items[:CAP]
    with open(os.path.join(OUT, '%s__%s.fa' % (arm, cls)), 'w') as fh:
        for qid, seq, ln, t0, t1, sample in items:
            fh.write('>%s\n%s\n' % (qid, seq))
    with open(os.path.join(OUT, '%s__%s.tsv' % (arm, cls)), 'w') as fh:
        fh.write('qid\tsample\tarm\tcls\trid\trlen\tnone_taxid\tarm_taxid\n')
        for qid, seq, ln, t0, t1, sample in items:
            fh.write('%s\t%s\t%s\t%s\t%s\t%d\t%d\t%s\n' % (qid, sample, arm, cls, qid.split('|')[3], ln, t0, t1))
    print('group %s %s n=%d' % (arm, cls, len(items)))
print('total groups:', len(groups))
