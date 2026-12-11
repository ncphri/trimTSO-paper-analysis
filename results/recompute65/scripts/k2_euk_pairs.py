#!/usr/bin/env python3
"""k2_euk_pairs.py nodes.dmp kraken_output.txt euk_names.txt stats.tsv
Kraken2 --paired output: ONE line per read PAIR (observed ext65 sanity):
  flag \t readid \t taxid \t len1|len2 \t seqstring(with |:| separator)
Pair removal rule: flag==C and taxid in Eukaryota subtree (2759) -> remove pair.
Mate-level (informational): split seqstring on |:|; a mate counts as euk-classified
if any non-zero taxid token in its own half is in the eukaryote subtree.
"""
import sys
from collections import defaultdict

EUK_ROOT = "2759"

def build_euk(nodes_dmp):
    children = defaultdict(list)
    with open(nodes_dmp) as f:
        for line in f:
            parts = [p.strip() for p in line.split("\t|")]
            if len(parts) < 2:
                continue
            children[parts[1]].append(parts[0])
    euk = set()
    stack = [EUK_ROOT]
    while stack:
        t = stack.pop()
        if t in euk:
            continue
        euk.add(t)
        stack.extend(children.get(t, []))
    return euk

def half_euk(half, euk):
    # mate counts as euk-classified if the MAJORITY of its classified bases
    # carry eukaryote-lineage taxid labels (informational metric).
    euk_b = other_b = 0
    for tok in half.replace("|:|", " ").split():
        if tok == "|:|":
            continue
        tid, _, cnt = tok.partition(":")
        if tid == "0" or not cnt.isdigit():
            continue
        if tid in euk:
            euk_b += int(cnt)
        else:
            other_b += int(cnt)
    return euk_b > 0 and euk_b >= other_b

def main():
    nodes, kout, names_out, stats_out = sys.argv[1:5]
    euk = build_euk(nodes)
    pairs = mate1_euk = mate2_euk = pair_euk = classified = pair_c_euk = 0
    with open(kout) as f, open(names_out, "w") as out:
        for line in f:
            a = line.rstrip("\n").split("\t")
            if len(a) < 4:
                sys.stderr.write("BAD_LINE: %.80s\n" % line)
                sys.exit(2)
            pairs += 1
            flag, rid, tid = a[0], a[1], a[2]
            seq = a[4] if len(a) > 4 else ""
            halves = seq.split("|:|")
            h1 = halves[0] if len(halves) > 0 else ""
            h2 = halves[1] if len(halves) > 1 else ""
            classified += (flag == "C")
            mate1_euk += half_euk(h1, euk)
            mate2_euk += half_euk(h2, euk)
            if flag == "C" and tid in euk:
                pair_euk += 1
                out.write(rid + "\n")
    with open(stats_out, "w") as f:
        f.write("pairs\t%d\n" % pairs)
        f.write("classified_pairs\t%d\n" % classified)
        f.write("mate1_euk\t%d\n" % mate1_euk)
        f.write("mate2_euk\t%d\n" % mate2_euk)
        f.write("pair_euk_removed\t%d\n" % pair_euk)
    print("OK pairs=%d classified=%d mate1_euk=%d mate2_euk=%d pair_euk=%d" %
          (pairs, classified, mate1_euk, mate2_euk, pair_euk))

main()
