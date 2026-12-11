#!/usr/bin/env python3
# mega_analyze.py — megahit 4 アーム成果物解析（BLAST 不使用・31-mer 正準化直接照合のみ）
# ① ペア相互分類（cmp2 形式・6 ペア両方向）② primer25/TSO30 motif ③ C_S13 EBV probe 帰属
# ④ SPAdes x7-only/E-vanished contig の megahit アーム側痕跡（SPAdes 損失が megahit でも起きるか否か）
# 出力先 = work/ext12/ のみ（ext10・ext11 は読取のみ）
import sys, os, time, re
from collections import Counter
sys.path.insert(0, "work/ext12")
import cmp2gf as C

MEGA = "work/ext12/mega_runs"
OUT = "work/ext12"
K = 31
SAMPLES = C.SAMPLES
ARMS = ["none", "x7"]
PAIRS = [("x7", "none")]
MOTIFS = C.__dict__.get("MOTIFS", None)

COMP = str.maketrans("ACGT", "TGCA")
def rc(s):
    return s.translate(COMP)[::-1]
def canon(k):
    a = rc(k)
    return k if k <= a else a
def kmers_set(s):
    return set(canon(s[i:i+K]) for i in range(len(s)-K+1))

def read_fasta(path):
    seqs = {}
    name = None
    buf = []
    with open(path) as f:
        for line in f:
            line = line.strip()
            if line.startswith(">"):
                if name is not None:
                    seqs[name] = "".join(buf)
                name = line[1:].split()[0]
                buf = []
            elif line:
                buf.append(line)
    if name is not None:
        seqs[name] = "".join(buf)
    return seqs

def load_mega(sample, arm):
    path = os.path.join(MEGA, f"{sample}__{arm}", f"{sample}_{arm}_contigs.fasta")
    if not os.path.exists(path):
        return {}
    return read_fasta(path)

def main():
    t0 = time.time()
    # ① ペア相互分類（cmp2 形式・cmp2gf.classify_direction 流用）
    pf = open(os.path.join(OUT, "mega_pairclass.tsv"), "w")
    print("pair\tdirection\tsample\tn_A\tpaired\tabsorbed_in_longer_B\tcontains_shorter_B\tdispersed\tpartial\tonly\tshort31\tn_B_absorbing_ge2_A\tmean_best_cov", file=pf)
    tot = {}
    for sample in SAMPLES:
        arms = {arm: load_mega(sample, arm) for arm in ARMS}
        for (A, B) in PAIRS:
            sa, sb = arms[A], arms[B]
            if not sa and not sb:
                continue
            if not sa:
                rows2, ab2 = C.classify_direction(sb, sa)
                line2, _ = C.dirline(f"mega_{A}_vs_{B}", f"{B}->{A}", sample, rows2, ab2, list(sb.keys()), [])
                print(f"mega_{A}_vs_{B}\t{A}->{B}\t{sample}\t0\t0\t0\t0\t0\t0\t0\t0\t0\t-", file=pf)
                print(line2, file=pf)
                continue
            if not sb:
                rows, ab = C.classify_direction(sa, sb)
                line, _ = C.dirline(f"mega_{A}_vs_{B}", f"{A}->{B}", sample, rows, ab, list(sa.keys()), [])
                print(line, file=pf)
                print(f"mega_{A}_vs_{B}\t{B}->{A}\t{sample}\t0\t0\t0\t0\t0\t0\t0\t0\t0\t-", file=pf)
                continue
            rows, ab = C.classify_direction(sa, sb)
            line, _ = C.dirline(f"mega_{A}_vs_{B}", f"{A}->{B}", sample, rows, ab, list(sa.keys()), [])
            rows2, ab2 = C.classify_direction(sb, sa)
            line2, _ = C.dirline(f"mega_{A}_vs_{B}", f"{B}->{A}", sample, rows2, ab2, list(sb.keys()), [])
            print(line, file=pf)
            print(line2, file=pf)
        sys.stdout.write(f"== {sample} pairclass done {time.time()-t0:.0f}s\n")
        sys.stdout.flush()
    pf.close()

    # ② motif 計測（primer25/TSO30・正逆鎖 exact）
    mf = open(os.path.join(OUT, "mega_motif.tsv"), "w")
    MOTIFS = {"TSO_FWD30": "AAGCAGTGGTATCAACGCAGAGTACATGGG",
              "PRIMER_FWD25": "AAGCAGTGGTATCAACGCAGAGTAC",
              "TSO_RC30": "CCCATGTACTCTGCGTTGATACCACTGCTT",
              "PRIMER_RC25": "GTACTCTGCGTTGATACCACTGCTT"}
    print("sample\tarm\tn_contigs\tTSO_FWD30\tPRIMER_FWD25\tTSO_RC30\tPRIMER_RC25", file=mf)
    for sample in SAMPLES:
        for arm in ARMS:
            seqs = load_mega(sample, arm)
            n = len(seqs)
            hits = {m: 0 for m in MOTIFS}
            for s in seqs.values():
                for m, pat in MOTIFS.items():
                    if s.count(pat) + rc(s).count(pat):
                        hits[m] += 1
            print(f"{sample}\t{arm}\t{n}\t{hits['TSO_FWD30']}\t{hits['PRIMER_FWD25']}\t{hits['TSO_RC30']}\t{hits['PRIMER_RC25']}", file=mf)
    mf.close()

    # ③ C_S13 EBV probe（SPAdes x7 EBV contig 394bp ＋ SPAdes none contig 437bp）の megahit アーム帰属
    probes = {}
    with open(os.path.join(OUT, "probe_ebv.fa")) as f:
        name = None; buf = []
        for line in f:
            line = line.strip()
            if line.startswith(">"):
                if name is not None:
                    probes[name] = "".join(buf)
                name = line[1:].split()[0]
                buf = []
            elif line:
                buf.append(line)
        if name is not None:
            probes[name] = "".join(buf)
    sample = "S20260289-C_S13_L001"
    of = open(os.path.join(OUT, "mega_ebv_check.tsv"), "w")
    print("probe\tarm\tbest_contig\tbest_cov\tunion_cov_all_contigs\tmax_exact_sub_len", file=of)
    for pname, pseq in sorted(probes.items()):
        tk = kmers_set(pseq)
        for arm in ARMS:
            seqs = load_mega(sample, arm)
            best, cov_best = None, 0.0
            covered_set = set()
            msl = 0
            for name, s in seqs.items():
                ks = kmers_set(s)
                inter = ks & tk
                covered_set |= inter
                cov = len(inter) / len(tk) if tk else 0.0
                if cov > cov_best:
                    cov_best, best = cov, name
                for i in range(len(pseq) - 20 + 1):
                    w = pseq[i:i+20]
                    if w in s or rc(w) in s:
                        msl = max(msl, 20)
            union_all = len(covered_set) / len(tk) if tk else 0.0
            print(f"{pname}\t{arm}\t{best}\t{cov_best:.4f}\t{union_all:.4f}\t{msl}", file=of)
    of.close()

    # ④ SPAdes x7-only / E-vanished contig の megahit アーム側痕跡（union coverage）
    tf = open(os.path.join(OUT, "mega_trace.tsv"), "w")
    print("subset\tsample\tspades_contig\tspades_len\tunion_in_megaE\tunion_in_megaGF\tunion_in_megaNone\tunion_in_megaX7\tprimer25", file=tf)
    subsets = {}
    # fasta2 から読み出し（ext11・読取のみ）
    for subset, fname, tag in [("x7_only_no_trace_in_E", "_x7_only_no_trace_in_E.fa", "x7:"),
                               ("redacted_vanished_in_x7", "_redacted_vanished_in_x7.fa", "E:")]:
        recs = {}
        for sample in SAMPLES:
            path = os.path.join("work/ext11/fasta2", f"{sample}{fname}")
            if not os.path.exists(path):
                continue
            lst = []
            name = None; buf = []
            for line in open(path):
                line = line.strip()
                if line.startswith(">"):
                    if name is not None:
                        lst.append((name, "".join(buf)))
                    m = re.search(re.escape(tag) + r"(\S+)", line)
                    name = m.group(1) if m else line[1:].split()[0]
                    buf = []
                elif line:
                    buf.append(line)
            if name is not None:
                lst.append((name, "".join(buf)))
            recs[sample] = lst
        subsets[subset] = recs
    # 痕跡判定（megahit アーム index）
    trace_agg = Counter()
    p25pat = "AAGCAGTGGTATCAACGCAGAGTAC"; p25rc = "GTACTCTGCGTTGATACCACTGCTT"
    for subset in ["x7_only_no_trace_in_E", "redacted_vanished_in_x7"]:
        for sample in SAMPLES:
            recs = subsets[subset].get(sample, [])
            if not recs:
                continue
            idxs = {}
            arms_seq = {}
            for arm in ["none", "x7"]:
                arms_seq[arm] = load_mega(sample, arm)
                # cmp2gf.build_index は (idx, lens) タプルを返す → [0] で idx のみ取得
                idxs[arm] = C.build_index(arms_seq[arm])[0] if arms_seq[arm] else {}
            for cname, cseq in recs:
                ks = kmers_set(cseq)
                npos = len(ks)
                row = [subset, sample, cname, len(cseq)]
                vals = {}
                for arm in ["none", "x7"]:
                    idx = idxs[arm]
                    covered = sum(1 for key in ks if key in idx)
                    vals[arm] = covered / npos if npos else 0.0
                has_p25 = (p25pat in cseq) or (p25rc in cseq)
                print(f"{subset}\t{sample}\t{cname}\t{len(cseq)}\t{vals['none']:.4f}\t{vals['x7']:.4f}\t{'yes' if has_p25 else 'no'}", file=tf)
                trace_agg[(subset, "n")] += 1
                for arm in ["none", "x7"]:
                    if vals[arm] >= 0.9:
                        trace_agg[(subset, arm)] += 1
                if has_p25:
                    trace_agg[(subset, "primer25")] += 1
    tf.close()
    agg = open(os.path.join(OUT, "mega_trace_agg.tsv"), "w")
    print("subset\tarmside\tn_ge0.9", file=agg)
    for subset in ["x7_only_no_trace_in_E", "redacted_vanished_in_x7"]:
        print(f"{subset}\tn_total\t{trace_agg[(subset,'n')]}", file=agg)
        for arm in ["none", "x7"]:
            print(f"{subset}\t{arm}\t{trace_agg[(subset, arm)]}", file=agg)
        print(f"{subset}\tprimer25\t{trace_agg[(subset,'primer25')]}", file=agg)
    agg.close()
    print("ALL DONE elapsed=%.0fs" % (time.time() - t0))

if __name__ == "__main__":
    main()
