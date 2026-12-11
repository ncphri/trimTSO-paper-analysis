#!/usr/bin/env python3
# analysis.py — ext13 総合解析:
#   ① per-sample per-arm 分類変化カウント（diffs gz）
#   ② per-arm per-class kraken2 taxid 構成（全変化リード・taxid→名称）
#   ③ 代表リード（WebBLAST XML）× kraken2 一致/不一致判定（lineage 一致含む）
#   ④ 代表リード正体判定（motif・長・blast 組織）
import gzip, os, re, sys, time, json
import urllib.request
import xml.etree.ElementTree as ET
from collections import Counter, defaultdict

BASE = 'work/ext13'
DIFFS = BASE + '/diffs_local'
GROUPS = BASE + '/groups'
OUT = BASE + '/analysis'
os.makedirs(OUT, exist_ok=True)
SAMPLES = ['20220010_S2_L001', '20220011_S3_L001', '20220012_S4_L001', 'NC_S96_L001',
           'S20260175-T_S1_L001', 'S20260176-F_S2_L001', 'S20260277-N_S1_L001',
           'S20260283-T_S7_L001', 'S20260289-C_S13_L001', 'S20260313-T_S37_L001']
ARMS = ['x7']
CLASSES = ['u2c', 'c2u', 'tx']

# --- ① カウント ---
counts = defaultdict(int)   # (sample, arm, cls) -> n
taxids = set()
rows_by = defaultdict(list)   # (arm,cls) -> [(sample, rid, classes, none_taxid, arm_taxid)]
for fn in sorted(os.listdir(DIFFS)):
    m = re.match(r'(.+?)__(x7)\.tsv\.gz$', fn)
    if not m:
        continue
    sample, arm = m.groups()
    with gzip.open(os.path.join(DIFFS, fn), 'rt') as fh:
        next(fh)  # header
        for line in fh:
            p = line.rstrip('\n').split('\t')
            if len(p) < 4:
                continue
            rid, classes, t0, t1 = p[0], p[1], p[2], p[3]
            cls = classes.split(',')
            for c in CLASSES:
                if c in cls:
                    counts[(sample, arm, c)] += 1
                    rows_by[(arm, c)].append((sample, rid, t0, t1))
                    taxids.add(int(t0))
                    taxids.add(int(t1))

# --- ② taxonomy 取得（efetch・15 件ずつ・3 回まで再試行）---
def fetch_taxonomy(ids):
    out = {}
    for k in range(0, len(ids), 15):
        chunk = [str(x) for x in ids[k:k + 15]]
        for attempt in range(3):
            try:
                url = ('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=taxonomy&retmode=xml&id=' +
                       ','.join(chunk))
                txt = urllib.request.urlopen(url, timeout=60).read().decode()
                root = ET.fromstring(txt)
                for t in root.iter('Taxon'):
                    tid = t.findtext('TaxId')
                    lin = set()
                    lx = t.find('LineageEx')
                    if lx is not None:
                        for x in lx:
                            lin.add(x.findtext('TaxId'))
                    out[tid] = {'name': t.findtext('ScientificName'), 'rank': t.findtext('Rank'),
                                'lineage': sorted(lin | {tid})}
                break
            except Exception as e:
                print('TAX FAIL %s try%d %s' % (chunk[:3], attempt + 1, e), file=sys.stderr)
                if attempt == 2:
                    pass
                time.sleep(2)
        time.sleep(0.5)
    return out

blast_taxids = set()
for g in ['E__c2u', 'E__tx', 'E__u2c', 'GF__c2u', 'GF__tx', 'GF__u2c', 'x7__c2u', 'x7__tx', 'x7__u2c']:
    with open(os.path.join(GROUPS, g + '.blast.tsv')) as fh:
        next(fh)
        for line in fh:
            p = line.rstrip('\n').split('\t')
            if p[6] and p[6].isdigit():
                blast_taxids.add(int(p[6]))
allids = sorted(taxids | blast_taxids)
print('taxonomy fetch: %d unique taxids' % len(allids), file=sys.stderr)
# taxonomy fetch（キャッシュファイルがあれば再利用・なければ efetch 取得）
tcache = os.path.join(OUT, 'taxonomy.json')
if os.path.exists(tcache) and os.path.getsize(tcache) > 1000:
    tax = json.load(open(tcache))
else:
    tax = fetch_taxonomy(allids)
    json.dump(tax, open(tcache, 'w'))

# --- ③ 代表リード blast × kraken2 一致判定 ---
# manifest（order）× blast tsv（qidx order）join
def verdict_row(mani, blast, cls):
    qid, sample, arm, cls2, rid, rlen, t0, t1 = mani
    qidx, acc, dfn, pident, alen, ev, btax = blast
    side = int(t1) if cls in ('u2c', 'tx') else int(t0)   # u2c/tx は arm 側・c2u は none 側
    agree = False
    if btax and btax.isdigit():
        bt = int(btax)
        agree = (bt == side) or (str(side) in tax.get(str(bt), {}).get('lineage', set()))
    return qid, sample, arm, cls, int(rlen), t0, t1, acc, dfn, pident, alen, ev, btax, side, agree

reprows = []
for (arm, cls) in [(a, c) for a in ARMS for c in CLASSES]:
    g = '%s__%s' % (arm, cls)
    mani = []
    with open(os.path.join(GROUPS, g + '.tsv')) as fh:
        next(fh)
        for line in fh:
            p = line.rstrip('\n').split('\t')
            mani.append((p[0], p[1], p[2], p[3], p[4], int(p[5]), int(p[6]), int(p[7])))
    bl = []
    with open(os.path.join(GROUPS, g + '.blast.tsv')) as fh:
        next(fh)
        for line in fh:
            p = line.rstrip('\n').split('\t')
            bl.append(p)
    # group fasta の配列を順序どおり取得（r1/r2 込み＝manifest 行と 1:1）
    fa_seq = []
    cur = None
    for line in open(os.path.join(GROUPS, g + '.fa')):
        line = line.strip()
        if line.startswith('>'):
            cur = None
        elif cur is None:
            fa_seq.append(line)
            cur = line
    if len(mani) != len(bl):
        print('MISMATCH %s mani=%d blast=%d' % (g, len(mani), len(bl)), file=sys.stderr)
    for m, b, sq in zip(mani, bl, fa_seq):
        reprows.append((verdict_row(m, b, cls), sq))

# --- ④ motif 判定（group fasta から配列取得）---
MOTIFS = ['AAGCAGTGGTATCAACGCAGAGTACATGGG', 'AAGCAGTGGTATCAACGCAGAGTAC',
          'CCCATGTACTCTGCGTTGATACCACTGCTT', 'GTACTCTGCGTTGATACCACTGCTT']
RC = {'A': 'T', 'C': 'G', 'G': 'C', 'T': 'A', 'N': 'N'}
def rc(s):
    return ''.join(RC.get(c, 'N') for c in reversed(s))
ALLMOT = [(m, rc(m)) for m in MOTIFS]

def motifs_in(seq, minlen=20):
    hit = []
    for m, mrc in ALLMOT:
        for s in (m, mrc):
            wins = [s[i:i + minlen] for i in range(len(s) - minlen + 1)]
            for w in wins:
                if w in seq:
                    hit.append(m[:12])
                    break
    return sorted(set(hit))

# rep rows に seq/motif を付加（group fasta の行順で 1:1 対応）
out2 = []
for (r, sq) in reprows:
    mo = motifs_in(sq) if sq else []
    out2.append(r + (len(sq), mo))

# --- 出力 ---
rep = open(os.path.join(OUT, 'reps_detail.tsv'), 'w')
rep.write('qid\tsample\tarm\tcls\trlen\tnone_taxid\tarm_taxid\taccession\tbdef\tpident\talen\tevalue\tblast_taxid\tside_taxid\tagree\tseqlen\tmotif\n')
for r in sorted(out2, key=lambda x: (x[3], x[2], x[1])):
    rep.write('\t'.join(str(x) for x in [
        r[0], r[1], r[2], r[3], r[4], r[5], r[6], r[7],
        (r[8] or '')[:60], r[9], r[10], r[11], r[12], r[13], r[14], r[15],
        '|'.join(r[16])]) + '\n')
rep.close()

# 一致率集計
agg = defaultdict(lambda: [0, 0, 0.0, 0.0])   # (arm,cls) -> [agree, total, mean_pident, mean_alen]
for r in out2:
    a = agg[(r[2], r[3])]
    a[0] += 1 if r[14] else 0
    a[1] += 1
    if r[9]:
        a[2] += float(r[9])
        a[3] += float(r[10] or 0)
rep2 = open(os.path.join(OUT, 'reps_summary.tsv'), 'w')
rep2.write('arm\tcls\tn_reps\tn_agree\tmean_pident\tmean_alen\n')
for (arm, cls) in [(a2, c2) for a2 in ARMS for c2 in CLASSES]:
    a = agg[(arm, cls)]
    n = a[1]
    mp = (a[2] / n) if n else 0
    ma = (a[3] / n) if n else 0
    rep2.write('%s\t%s\t%d\t%d\t%.1f\t%.0f\n' % (arm, cls, n, a[0], mp, ma))
rep2.close()

# --- 正体判定（rep 単位）---
vid = open(os.path.join(OUT, 'reps_verdict.tsv'), 'w')
vid.write('qid\tarm\tcls\tsample\trlen\tmotif\tblast_organism\tpident\talen\tverdict\n')
for r in sorted(out2, key=lambda x: (x[3], x[2], x[1])):
    qid, sample, arm, cls, rlen, t0, t1, acc, dfn, pident, alen, ev, btax, side, agree, slen, mo = r
    bt = int(btax) if btax and btax.isdigit() else None
    if mo:
        v = 'TSO/primer 断片（junk 系）'
    elif slen and slen < 50:
        v = '短断片（<50bp・junk 系）'
    elif bt:
        org = tax.get(str(bt), {}).get('name', '')
        if 'virus' in org.lower() or 'phage' in org.lower():
            v = 'ウイルス（実領域）'
        elif tax.get(str(bt), {}).get('rank') == 'species':
            v = 'taxid %d（実領域・bacteria/euk）' % bt
        else:
            v = 'taxid %d（実領域）' % bt
    else:
        v = 'blast ヒットなし（不明）'
    vid.write('\t'.join(str(x) for x in [
        qid, arm, cls, sample, rlen, '|'.join(mo), (dfn or '')[:48],
        pident, alen, v]) + '\n')
vid.close()

# --- ② kraken2 taxid 構成（全変化リード・上位 12）---
comp = open(os.path.join(OUT, 'k2taxid_composition.tsv'), 'w')
comp.write('arm\tcls\ttaxid\tname\trank\tcount\n')
for (arm, cls) in [(a2, c2) for a2 in ARMS for c2 in CLASSES]:
    cc = Counter()
    ccn = {}
    for (sample, rid, t0, t1) in rows_by[(arm, cls)]:
        side = int(t1) if cls in ('u2c', 'tx') else int(t0)
        cc[side] += 1
        ccn[side] = side
    for t, n in cc.most_common(12):
        ti = tax.get(str(t), {})
        comp.write('%s\t%s\t%d\t%s\t%s\t%d\n' % (arm, cls, t, ti.get('name', '?'), ti.get('rank', '?'), n))
comp.close()

# --- ① per-sample counts ---
cnt = open(os.path.join(OUT, 'change_counts.tsv'), 'w')
cnt.write('sample\tarm\tu2c\tc2u\ttx\n')
for s in SAMPLES:
    for arm in ARMS:
        cnt.write('%s\t%s\t%d\t%d\t%d\n' % (s, arm,
            counts.get((s, arm, 'u2c'), 0), counts.get((s, arm, 'c2u'), 0), counts.get((s, arm, 'tx'), 0)))
cnt.close()
print('ANALYSIS DONE: reps=%d taxids=%d' % (len(out2), len(tax)), file=sys.stderr)
