import pysam, collections
st={}
sf=pysam.AlignmentFile("work/ext62/work/seg62.bam")
for r in sf:
    if r.is_unmapped or r.is_secondary or r.is_supplementary or r.mapping_quality<30: continue
    typ,lib,mate,idx,or_,pool=r.query_name.split("|")
    if typ not in ("p5_prediv","p3_suf"): continue
    if r.reference_name=="chrM": continue
    jpos=r.reference_start if (or_=="5p")!=(r.is_reverse) else r.reference_end
    s=st.setdefault(typ,{"bins":collections.Counter(),"chrs":collections.Counter(),"n":0})
    s["n"]+=1; s["bins"][(r.reference_name,jpos//1000)]+=1; s["chrs"][r.reference_name]+=1
for typ in sorted(st):
    s=st[typ]; b=s["bins"].most_common(); n=s["n"]
    top10=sum(c for _,c in b[:10])
    print(typ,"noChrM n=%d nchr=%d bins=%d top1=%.4f top10=%.4f top=%s"%(n,len(s["chrs"]),len(b),b[0][1]/n,top10/n,b[:3]))
