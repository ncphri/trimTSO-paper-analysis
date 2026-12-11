#!/usr/bin/env python3
# gen19.py — ext19: 正解付き合成リード生成（ウイルス insert 源＋実データ挿入長分布）
# - クラス定義・変異アダプタ RNG は synth8(/tmp/syn8/synth8.py) 準拠（ext17 gen17.py と同一）
# - insert 源 = ウイルス 6 種 70%（SARS-CoV-2 15 / RSV-A 13 / Rhinovirus A 12 / EBV 12 /
#   TTV 10 / HPV16 8）＋ ヒト chr1 15 ＋ 口腔細菌 15（S.mitis 6 / V.parvula 5 / P.copri 4）
#   根拠: 実データ kraken2 virus_clade 上位（SARS-CoV-2 2697049・RSV-A 208893）＋
#   本番 AutoRef 実在（SARS-CoV-2 OV195202 / RSV NC_001803・PQ762999 / Rhinovirus A46 PV178441）＋
#   BRIEF 指定 EBV ＋ ubiquitous TTV/HPV16。背景は実データ classified 上位（human 8.75%・
#   Streptococcus/Veillonella/P.copri）を少量維持。全 accession は DB seqid2taxid.map 実在確認済み。
# - insert 長 = 実データ 10 サンプル実測挿入長分布（real_insert_hist.tsv ALL 行・0-301bp）から
#   サンプルサイズ重み付きサンプリング（ext17 の 100-130bp 択一から改訂）
# - R2 = rc(R1)（ext17 と同一の簡略化）・品質 Q37 一定
import gzip, random, os, sys, bisect, collections
G = "work/ext19/genomes"
OUT = "work/ext19"
GENOMES = [  # (taxid, file tag, weight)
    ("2697049", "SARS-CoV-2", 15), ("208893", "RSV-A", 13), ("147711", "RhinovirusA", 12),
    ("10376", "EBV", 12), ("687340", "TTV", 10), ("333760", "HPV16", 8),
    ("9606", "human_chr1", 15), ("28037", "Smitis", 6), ("29466", "Vparvula", 5),
    ("165179", "Pcopri", 4),
]
VIRUS_TAX = {"2697049", "208893", "147711", "10376", "687340", "333760"}
seqs = {}
for tax, tag, w in GENOMES:
    s = ""
    for ln in open(f"{G}/{tax}_{tag}.fa"):
        if not ln.startswith(">"):
            s += ln.strip()
    assert len(s) > 3000, (tax, len(s))
    seqs[tax] = s
# 実データ挿入長分布（ALL・per-mate insert 推定長）
lens = []
wts = []
for ln in open(f"{OUT}/real_insert_hist.tsv"):
    if ln.startswith("scope"):
        continue
    sc, L, n = ln.rstrip("\n").split("\t")
    if sc == "ALL":
        lens.append(int(L)); wts.append(int(n))
tot = sum(wts)
cum = []
acc = 0
for w in wts:
    acc += w; cum.append(acc)
assert acc == tot
MAXINS = max(l for l, w in zip(lens, wts) if w > 0)
def sample_ins(rng):
    return lens[bisect.bisect(cum, rng.random() * tot)]
print(f"INS_DIST kinds={len(lens)} total={tot} max={MAXINS} p50~{lens[bisect.bisect(cum, tot*0.5)]}")
def rc(s):
    return s.translate(str.maketrans("ACGT", "TGCA"))[::-1]
TSO = "AAGCAGTGGTATCAACGCAGAGTACATGGG"
TSOR = rc(TSO)
errrng = random.Random(4242)  # synth8 と同一（変異アダプタ文字列を一致させる）
def mm(s, positions):
    l = list(s)
    for p in positions:
        orig = l[p]
        l[p] = errrng.choice([b for b in "ACGT" if b != orig])
    return "".join(l)
E1_TSO = mm(TSO, [2])
E2_TSO = mm(TSO, [15, 20])
E1_TSOR = mm(TSOR, [2])
def build(cls, ins0):
    if cls == "C01_t5full":     return TSO + ins0
    if cls == "C02_t5N4":       return "NNNN" + TSO[4:] + ins0
    if cls == "C03_t5K2":       return "AC" + TSO + ins0
    if cls == "C04_t5K6":       return "ACGTAC" + TSO + ins0
    if cls == "C05_t5x2":       return TSO + TSO + ins0
    if cls == "C06_t5x3":       return TSO * 3 + ins0
    if cls == "C07_t3rc":       return rc(ins0) + TSOR
    if cls == "C08_t3fwdB":     return ins0 + TSO[4:]
    if cls == "C09_t5rc":       return TSOR + rc(ins0)
    if cls == "C10_clean":      return ins0
    if cls == "D01_t5t3rc":     return TSO + ins0 + TSOR
    if cls == "D02_t5t3fwd":    return TSO + ins0 + TSO[4:]
    if cls == "D03_t3rc5fwd":   return TSOR + rc(ins0) + TSO
    if cls == "D04_t3dimer":    return TSOR + TSOR
    if cls == "E01_err1mm_t5full": return E1_TSO + ins0
    if cls == "E02_err2mm_t5full": return E2_TSO + ins0
    if cls == "E03_err1mm_t3rc":   return rc(ins0) + E1_TSOR
    raise ValueError(cls)
JUNK = {"D04_t3dimer"}
# プールA = ext15 §2(a) 実データリード比（100,000 ペア・ext17 と同一）
POOL_A = [
    ("C10_clean", 46163), ("C01_t5full", 13733), ("C05_t5x2", 13733), ("C06_t5x3", 13733),
    ("C07_t3rc", 12147), ("D01_t5t3rc", 210),
    ("E01_err1mm_t5full", 118), ("E02_err2mm_t5full", 10), ("E03_err1mm_t3rc", 127),
    ("C09_t5rc", 3), ("D04_t3dimer", 4), ("D02_t5t3fwd", 16),
    ("C08_t3fwdB", 1), ("D03_t3rc5fwd", 1), ("C04_t5K6", 1),
]
# プールB = §2(b) 差分プール内正規化（40,000 ペア・ext17 と同一）
POOL_B = [
    ("E01_err1mm_t5full", 17260), ("E02_err2mm_t5full", 1460), ("E03_err1mm_t3rc", 18560),
    ("D02_t5t3fwd", 2360), ("C08_t3fwdB", 188), ("D03_t3rc5fwd", 76),
    ("C03_t5K2", 10), ("C04_t5K6", 86),
]
taxes = [t for t, _, _ in GENOMES]
weights = [w for _, _, w in GENOMES]
def gen(pool, counts, seed):
    rng = random.Random(seed)
    d = f"{OUT}/{pool}"
    os.makedirs(d, exist_ok=True)
    f1 = gzip.open(f"{d}/SYN_{pool}_R1.fastq.gz", "wt")
    f2 = gzip.open(f"{d}/SYN_{pool}_R2.fastq.gz", "wt")
    truth = open(f"{d}/truth_{pool}.tsv", "w")
    truth.write("readid\tpool\tclass\ttruth_taxid\tis_virus\tinsert_len\n")
    i = 0
    ins_hist = collections.Counter()
    for cls, n in counts:
        for _ in range(n):
            i += 1
            rid = f"{pool}_{i:06d}"
            tax = rng.choices(taxes, weights=weights)[0]
            g = seqs[tax]
            if cls in JUNK:
                r1 = build(cls, "")
                tt = 0
                il = 0
            else:
                il = sample_ins(rng)
                p = rng.randint(0, len(g) - max(il, 1) - 1)
                ins0 = g[p:p + il] if il > 0 else ""
                r1 = build(cls, ins0)
                tt = tax
            r2 = rc(r1)
            f1.write(f"@{rid}\n{r1}\n+\n{'F' * len(r1)}\n")
            f2.write(f"@{rid}\n{r2}\n+\n{'F' * len(r2)}\n")
            truth.write(f"{rid}\t{pool}\t{cls}\t{tt}\t{1 if tt in VIRUS_TAX else 0}\t{il}\n")
            ins_hist[il] += 1
    f1.close(); f2.close(); truth.close()
    print(f"GEN_OK {pool} pairs={i} classes={len(counts)} ins_mean={sum(k*v for k,v in ins_hist.items())/i:.1f}")
gen("poolA", POOL_A, 1901)
gen("poolB", POOL_B, 1902)
print("E1_TSO", E1_TSO); print("E2_TSO", E2_TSO); print("E1_TSOR", E1_TSOR)
