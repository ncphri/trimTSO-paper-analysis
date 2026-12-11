COLS=["label","arm","mate","ntot","nres","at_5p","near5p_junk","at_3p","int_next_TSO","int_adapter_prefix","int_diverged_mid","int_polyA","int_other","p5_full","p5_suf","p5_prediv","p3_full","p3_suf","p3_pre","p3_sufdiv","f30"]
def load(path):
    rows=[]
    for line in open(path):
        t=line.rstrip("\n").split("\t")
        if len(t)==len(COLS): rows.append(dict(zip(COLS,t)))
    return rows
r62=load("work/ext62/out/posclass62_counts.tsv")
r64=load("work/ext64/out/posclass64_s13.tsv")
grp={"20220003_S1_raw","20220013_S5_raw","20220014_S6_raw","20220016_S7_raw","20220017_S8_raw","20220018_S9_raw","20220019_S10_raw","20220024_S11_raw","20220025_S12_raw","20220031_S14_raw","20220032_S15_raw","20220036_S16_raw","Undetermined_S0_raw"}
NUM=COLS[3:]
def agg(rows,labels):
    tot={k:0 for k in NUM}
    for r in rows:
        if r["arm"]=="none" and r["label"] in labels:
            for k in NUM: tot[k]+=int(r[k])
    return tot
old=agg(r62,grp)
s13_old=agg(r62,{"20220026_S13_raw_none_truncated"})
s13_new=agg(r64,{"20220026_S13_raw_rerun"})
new={k:old[k]+s13_new[k] for k in NUM}
def fmt(t,tag):
    n=t["ntot"]
    print("%s: ntot=%d nres=%d A(p5_prediv)=%d C_suf(p3_suf)=%d p5_full=%d p5_suf=%d B(p3_full)=%d C_pre(p3_pre)=%d C_sufdiv(p3_sufdiv)=%d at_5p=%d at_3p=%d" % (
        tag,n,t["nres"],t["p5_prediv"],t["p3_suf"],t["p5_full"],t["p5_suf"],t["p3_full"],t["p3_pre"],t["p3_sufdiv"],t["at_5p"],t["at_3p"]))
    for k in ["p5_prediv","p3_suf","p3_sufdiv","p3_pre","p3_full"]:
        if t[k] and n: print("   %s: %d (%.2f/million)" % (k,t[k],t[k]/n*1e6))
fmt(old,"62 old (12+Undet, S13 excluded)")
print("  62 S13 partial row:", dict((k,s13_old[k]) for k in ["ntot","nres","p5_prediv","p3_suf","p3_sufdiv"]))
fmt(s13_new,"64 S13 rerun (max salvage)")
fmt(new,"UPDATED (13+Undet incl. max-salvage S13)")
miss=2*1213964-s13_new["ntot"]
tot_full=new["ntot"]+miss
print("missing_R1_unrecoverable=%d  share_of_updated_group=%.2f%%" % (miss, miss/tot_full*100))
print("sensitivity: if ALL missing were A-type -> A rate=%.1f/million vs REAL12 170102/million (ratio 1/%.0f)" % ((new["p5_prediv"]+miss)/tot_full*1e6, 170102/((new["p5_prediv"]+miss)/tot_full*1e6)))
