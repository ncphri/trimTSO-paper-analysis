#!/usr/bin/env python3
"""fastq_filter_excl.py names.txt R1 R2 out_R1.gz out_R2.gz stats.tsv
Remove pairs whose read name (first header token) is in names.txt.
Streams gzip fastq; asserts R1/R2 name pairing line-by-line.
Writes stats: kept removed total name_mismatch rc=0 on success."""
import gzip, sys

def op(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)

def main():
    names_f, r1p, r2p, o1p, o2p, statp = sys.argv[1:7]
    excl = set()
    with open(names_f) as f:
        for line in f:
            n = line.strip()
            if n:
                excl.add(n)
    total = removed = kept = mismatch = 0
    with op(r1p) as f1, op(r2p) as f2, \
         gzip.open(o1p, "wt") as g1, gzip.open(o2p, "wt") as g2:
        while True:
            h1 = f1.readline()
            if not h1:
                break
            s1 = f1.readline(); p1 = f1.readline(); q1 = f1.readline()
            h2 = f2.readline()
            s2 = f2.readline(); p2 = f2.readline(); q2 = f2.readline()
            if not (s1 and p1 and q1 and h2 and s2 and p2 and q2):
                sys.stderr.write("TRUNCATED_RECORD at pair %d\n" % total)
                sys.exit(2)
            n1 = h1[1:].split()[0]
            n2 = h2[1:].split()[0]
            if n1 != n2:
                mismatch += 1
                if mismatch <= 3:
                    sys.stderr.write("NAME_MISMATCH %s vs %s\n" % (n1, n2))
            total += 1
            if n1 in excl:
                removed += 1
            else:
                kept += 1
                g1.write(h1); g1.write(s1); g1.write(p1); g1.write(q1)
                g2.write(h2); g2.write(s2); g2.write(p2); g2.write(q2)
    if mismatch:
        sys.stderr.write("NAME_MISMATCH total=%d -> abort\n" % mismatch)
        sys.exit(3)
    if total != kept + removed:
        sys.stderr.write("COUNT_INCONSISTENT\n")
        sys.exit(4)
    with open(statp, "w") as f:
        f.write("total\t%d\nremoved\t%d\nkept\t%d\n" % (total, removed, kept))
    print("OK total=%d removed=%d kept=%d" % (total, removed, kept))

main()
