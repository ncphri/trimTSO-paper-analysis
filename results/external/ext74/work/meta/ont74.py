#!/usr/bin/env python3
# ont74.py — esummary(ont_sm9n_sum.xml)+efetch(ont_expr_*.xml) を解析して候補表を作る
import re, html, glob, os, csv
base = os.path.dirname(os.path.abspath(__file__))
x = open(os.path.join(base, "ont_sm9n_sum.xml")).read()
docs = re.split(r"<DocSum>", x)[1:]
rows = {}
for d in docs:
    exp = html.unescape(re.search(r'<Item Name="ExpXml" Type="String">(.*?)</Item>', d, re.S).group(1))
    runs = html.unescape(re.search(r'<Item Name="Runs" Type="String">(.*?)</Item>', d, re.S).group(1))
    title = re.search(r"<Title>(.*?)</Title>", exp).group(1)
    instr = re.search(r'<Instrument OXFORD_NANOPORE="([^"]+)"', exp)
    plat = re.search(r'<Platform instrument_model="([^"]+)"', exp)
    lib = re.search(r"<LIBRARY_NAME>(.*?)</LIBRARY_NAME>", exp)
    strat = re.search(r"<LIBRARY_STRATEGY>(.*?)</LIBRARY_STRATEGY>", exp)
    study = re.search(r'<Study acc="(SRP\d+)"', exp)
    bio = re.search(r"<Biosample>(SAMN\d+)", exp)
    for m in re.finditer(r'<Run acc="(SRR\d+)" total_spots="(\d+)" total_bases="(\d+)"', runs):
        rows[m.group(1)] = dict(srr=m.group(1), spots=int(m.group(2)), bases=int(m.group(3)),
                                title=title, plat=(plat.group(1) if plat else "?"),
                                lib=lib.group(1) if lib else "", strat=strat.group(1) if strat else "",
                                study=study.group(1) if study else "?", biosample=bio.group(1) if bio else "",
                                alias="")
# RUN alias from efetch packages
for f in glob.glob(os.path.join(base, "ont_expr_*.xml")):
    t = open(f).read()
    for m in re.finditer(r'<RUN accession="(SRR\d+)" alias="([^"]*)"[^>]*total_spots="(\d+)"', t):
        if m.group(1) in rows:
            rows[m.group(1)]["alias"] = m.group(2)
out = sorted(rows.values(), key=lambda r: r["bases"])
with open(os.path.join(base, "..", "..", "score", "ont_candidates74.tsv"), "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(out[0].keys()), delimiter="\t")
    w.writeheader()
    for r in out:
        w.writerow(r)
print("total runs:", len(out))
filt = [r for r in out if "filtered" in r["alias"].lower()]
nofilt = [r for r in out if r["alias"] and "filtered" not in r["alias"].lower()]
noalias = [r for r in out if not r["alias"]]
print("alias contains 'filtered':", len(filt), "| alias w/o filtered:", len(nofilt), "| alias missing:", len(noalias))
print("\n-- smallest 20 (candidates; MB=bases/4 est gz~1/3) --")
for r in out[:20]:
    print(r["srr"], r["spots"], "%.1fMB" % (r["bases"] / 1e6), r["plat"], r["strat"], "|", r["alias"][:60], "|", r["title"][:60])
print("\n-- alias w/o 'filtered' (untrimmed candidates) --")
for r in nofilt[:25]:
    print(r["srr"], r["spots"], "%.1fMB" % (r["bases"] / 1e6), r["plat"], r["strat"], "|", r["alias"][:60], "|", r["title"][:55])
