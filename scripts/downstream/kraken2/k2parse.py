#!/usr/bin/env python3
# k2parse.py — kraken2_output.txt → per-read tsv (readid, flag, taxid) ＋ 要約（classified% 検証用）
# 引数: run_dir, sample, arm
import sys, os

O, S, ARM = sys.argv[1], sys.argv[2], sys.argv[3]
BASE = 'work/ext13'
outp = os.path.join(BASE, 'k2reads', '%s__%s.tsv' % (S, ARM))
total = 0
classified = 0
with open(os.path.join(O, 'kraken2_output.txt')) as fh:
    with open(outp, 'w') as out:
        for line in fh:
            p = line.split('\t')
            flag = p[0].strip()
            total += 1
            if flag == 'C':
                classified += 1
                out.write('%s\tC\t%d\n' % (p[1].strip(), int(p[2])))
            else:
                out.write('%s\tU\t0\n' % p[1].strip())
pct = 100.0 * classified / total if total else 0.0
rp_pct = None
rp = os.path.join(O, 'kraken2_report.txt')
try:
    with open(rp) as fh:
        first = fh.readline().split('\t')
        rp_pct = float(first[0].strip().rstrip('%'))
except Exception:
    pass
print('PARSE %s %s total=%d classified=%d pct=%.4f report_root_pct=%s'
      % (S, ARM, total, classified, pct, rp_pct))
