#!/usr/bin/env python3
# urlapi_blast.py — NCBI WebBLAST URL API（Put/Get・curl 代わりに urllib）
# 理由 = blastn -remote は .32 の DNS A レコード（CDN IP 34.107.134.59）がネットワーク遮断で hang・
#        ローカル conda blastn は -remote で接続すらしない（broken remote）。URL API は curl 実渀で動作実証済み。
# 引数 = group fasta パス（例 work/ext13/groups/redacted__c2u.fa）
# 出力 = <group>.xml（生 XML）＋ <group>.blast.tsv（qidx, accession, def, pident, alen, evalue, taxid, organism）
# 使い方 = submit|poll|parse モード（submit で RID を RID ファイルに保存、poll で完了待ち、parse で tsv 化）
import os, re, sys, time, json, urllib.request, urllib.parse

FASTA = sys.argv[1]
MODE = sys.argv[2] if len(sys.argv) > 2 else 'submit'
BASE = 'https://blast.ncbi.nlm.nih.gov/Blast.cgi'
GROUP = os.path.basename(FASTA).replace('.fa', '')
XMLP = os.path.join(os.path.dirname(FASTA), GROUP + '.xml')
RIDF = os.path.join(os.path.dirname(FASTA), GROUP + '.rid')
TBLF = os.path.join(os.path.dirname(FASTA), GROUP + '.blast.tsv')

seqs = []
hdr = None
for line in open(FASTA):
    line = line.strip()
    if line.startswith('>'):
        hdr = line[1:]
    elif hdr is not None and line:
        seqs.append((hdr, line))
        hdr = None
print('nseq=%d' % len(seqs), file=sys.stderr)

fasta = ''.join('>%s\n%s\n' % (h, s) for h, s in seqs)


def post(params, timeout=90):
    data = urllib.parse.urlencode(params).encode()
    req = urllib.request.Request(BASE, data=data)
    return urllib.request.urlopen(req, timeout=timeout).read().decode()


def get(rid, fmt, timeout=90):
    url = '%s?CMD=Get&FORMAT_TYPE=%s&RID=%s&ALIGNMENTS=5&DESCRIPTIONS=off' % (BASE, fmt, rid)
    return urllib.request.urlopen(url, timeout=timeout).read().decode()


if MODE == 'submit':
    params = {'CMD': 'Put', 'PROGRAM': 'blastn', 'DATABASE': 'core_nt',
              'QUERY': fasta, 'EXPECT': '1e-5', 'FILTER': 'D',
              'HITLIST_SIZE': '10', 'ALIGNMENTS': '5', 'FORMATTYPE': 'XML'}
    txt = post(params)
    m = re.search(r'RID%3D([A-Z0-9]+)', txt) or re.search(r'RID\s*=\s*([A-Z0-9]+)', txt)
    m2 = re.search(r'RTOE%3D(\d+)', txt) or re.search(r'RTOE\s*=\s*(\d+)', txt)
    rid = m.group(1) if m else None
    rtoe = int(m2.group(1)) if m2 else 30
    if not rid:
        print('SUBMIT FAILED: ' + txt[:400])
        sys.exit(1)
    open(RIDF, 'w').write(rid)
    print('SUBMITTED %s rid=%s rtoe=%d nseq=%d' % (GROUP, rid, rtoe, len(seqs)))
    sys.exit(0)

if MODE == 'poll':
    rid = open(RIDF).read().strip()
    for i in range(40):
        txt = get(rid, 'XML')
        if 'Status=READY' in txt:
            if '<Hit' in txt:
                open(XMLP, 'w').write(txt)
                print('READY %s len=%d hits=%d' % (GROUP, len(txt), txt.count('<Hit')))
                sys.exit(0)
            # Status=READY だが結果なし → もう一度取得
            time.sleep(5)
            txt = get(rid, 'XML')
            if '<Hit' in txt:
                open(XMLP, 'w').write(txt)
                print('READY %s len=%d hits=%d' % (GROUP, len(txt), txt.count('<Hit>')))
                sys.exit(0)
            print('READY_EMPTY %s len=%d' % (GROUP, len(txt)))
            sys.exit(0)
        time.sleep(15)
    print('POLL TIMEOUT %s' % GROUP)
    sys.exit(1)

if MODE == 'parse':
    from xml.etree import ElementTree as ET
    try:
        root = ET.parse(XMLP).getroot()
    except Exception as e:
        print('PARSE FAIL %s %s' % (GROUP, e))
        sys.exit(1)
    # esummary バッチで taxid 取得
    hits = []
    for it in root.iter('Iteration'):
        qnum = int(it.findtext('Iteration_iter-num'))
        h = it.find('Iteration_hits')
        if h is None:
            hits.append((qnum, None, None, None, None, None, None, None))
            continue
        top = h.find('Hit') if h is not None else None
        if top is None:
            hits.append((qnum, None, None, None, None, None, None, None))
            continue
        acc = top.findtext('Hit_accession')
        dfn = top.findtext('Hit_def') or ''
        did = top.findtext('Hit_id') or ''
        gim = re.match(r'gi\|(\d+)\|', did)
        gi = gim.group(1) if gim else None
        hsps = top.find('Hit_hsps')
        hsps = hsps.findall('Hsp') if hsps is not None else []
        if hsps:
            b = hsps[0]
            ident = float(b.findtext('Hsp_identity'))
            hf, ht = int(b.findtext('Hsp_hit-from')), int(b.findtext('Hsp_hit-to'))
            gaps = int(b.findtext('Hsp_gaps') or 0)
            alen = abs(ht - hf) + 1 + gaps
            pident = 100.0 * ident / alen
            ev = b.findtext('Hsp_evalue')
        else:
            pident = alen = ev = None
        hits.append((qnum, acc, dfn, pident, alen, ev, gim and gi, None))
    ids = [h[6] for h in hits if h[6]]
    taxmap = {}
    # esummary を 20 件ずつ 2 回に分割（失敗した個別 id は 3 回まで単体再試行）
    for k in range(0, len(ids), 20):
        chunk = ids[k:k + 20]
        for attempt in range(3):
            try:
                es = urllib.request.urlopen(
                    'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=nuccore&format=json&id=' +
                    ','.join(chunk), timeout=60).read().decode()
                j = json.loads(es)
                uids = j.get('result', {}).get('uids', [])
                for i2, u in enumerate(uids):
                    if i2 < len(chunk):
                        d = j['result'][str(u)]
                        taxmap[chunk[i2]] = d.get('taxid')
                break
            except Exception as e:
                print('ESUMMARY FAIL %s attempt=%d %s' % (GROUP, attempt + 1, e), file=sys.stderr)
                if attempt == 2:
                    taxmap[chunk[0]] = None
                time.sleep(2)
    missing = [i for i in ids if i not in taxmap or taxmap[i] is None]
    for i in missing[:10]:
        for attempt in range(3):
            try:
                es = urllib.request.urlopen(
                    'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=nuccore&format=json&id=' + i,
                    timeout=60).read().decode()
                j = json.loads(es)
                u = j.get('result', {}).get('uids', [None])[0]
                if u:
                    taxmap[i] = j['result'][str(u)].get('taxid')
                break
            except Exception:
                if attempt == 2:
                    break
                time.sleep(2)
    with open(TBLF, 'w') as out:
        out.write('qidx\taccession\tdef\tpident\talen\tevalue\ttaxid\n')
        for qnum, acc, dfn, pident, alen, ev, gi, _ in hits:
            out.write('%d\t%s\t%s\t%s\t%s\t%s\t%s\n' % (
                qnum, acc, dfn, '' if pident is None else '%.2f' % pident,
                '' if alen is None else alen, '' if ev is None else ev,
                '' if gi is None else taxmap.get(gi, '?')))
    print('PARSED %s hits=%d esum=%d missing=%d' % (GROUP, len(hits), len(taxmap), len(missing)))
    sys.exit(0)
print('unknown mode', file=sys.stderr)
sys.exit(1)
