#!/usr/bin/env python3
# meta74.py — sra_expr_4runs.xml + biosample_2.xml を解析してメタ表を出力
import re, sys, os
base = os.path.dirname(os.path.abspath(__file__))
x = open(os.path.join(base, "sra_expr_4runs.xml")).read()
for p in re.split(r"(?=<EXPERIMENT_PACKAGE>)", x):
    if "EXPERIMENT accession" not in p:
        continue
    acc = re.search(r'<EXPERIMENT accession="(SRX\d+)" alias="([^"]*)"', p)
    title = re.search(r"<TITLE>(.*?)</TITLE>", p)
    desc = re.search(r"<DESIGN_DESCRIPTION>(.*?)</DESIGN_DESCRIPTION>", p, re.S)
    plat = re.search(r"<INSTRUMENT_MODEL>(.*?)</INSTRUMENT_MODEL>", p)
    lib = re.search(r"<LIBRARY_NAME>(.*?)</LIBRARY_NAME>", p)
    lay = re.search(r"<LIBRARY_LAYOUT><(SINGLE|PAIRED)", p)
    runs = re.findall(r'<RUN accession="(SRR\d+)"[^>]*total_spots="(\d+)" total_bases="(\d+)"[^>]*avg_spots_length="([\d.]+)"', p)
    sub = re.search(r'<SUBMISSION lab_name="([^"]*)" center_name="([^"]*)"', p)
    upd = re.findall(r'<(Submission|Update) [^>]*date="([^"]*)"', p)
    print("SRX:", acc.groups() if acc else "?", "| lib:", lib.group(1) if lib else "?",
          "| plat:", plat.group(1) if plat else "?", "| layout:", lay.group(1) if lay else "?")
    print("  title:", title.group(1) if title else "?")
    print("  desc:", desc.group(1).strip() if desc else "?")
    print("  sub:", sub.groups() if sub else "?", "| dates:", upd)
    for r in runs:
        print("  RUN:", r)
    print()
print("=== BIOSAMPLE ===")
b2 = open(os.path.join(base, "biosample_2.xml")).read()
pat = re.compile(r'<Attribute attribute_name="([^"]+)"[^>]*>([^<]*)</Attribute>')
for b in re.split(r"(?=<BioSample )", b2):
    if "accession=" not in b:
        continue
    acc = re.search(r'<BioSample accession="(SAMN\d+)"', b)
    print("BioSample:", acc.group(1) if acc else "?")
    for k, v in pat.findall(b):
        print("   ", k, "=", v)
    for t in re.findall(r"<Title>(.*?)</Title>", b):
        print("    Title:", t)
