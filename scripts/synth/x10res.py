
import gzip, collections
B="work/ext33"
def rc(s): return s.translate(str.maketrans("ACGT","TGCA"))[::-1]
truth={}
for ln in open(f"{B}/poolJ/truth_poolJ.tsv"):
    if ln.startswith("readid"): continue
    f=ln.rstrip("\n").split("\t")
    truth[f[0]]=(f[1],int(f[3]),f[7])
def load(p):
    d={}
    with gzip.open(p,"rt") as f:
        while True:
            h=f.readline()
            if not h: break
            s=f.readline().strip(); f.readline(); f.readline()
            d[h[1:].split()[0]]=s
    return d
out={}
for arm in ("x10","x7"):
    out[arm]={m:load(f"{B}/trims/poolJ/SYN_poolJ_{arm}_R{m}.fastq.gz") for m in (1,2)}
def clean(o1,o2,ins):
    r1=o1.get(ins and None) # placeholder
def isclean(arm,rid,ins):
    o1,o2=out[arm][1],out[arm][2]
    r1=o1.get(rid); r2=o2.get(rid)
    e1=(r1 is not None and (r1==ins or (ins and r1 in ins)))
    e2=(r2 is not None and (r2==rc(ins) or (ins and r2 in rc(ins))))
    return e1 and e2
def isexact(arm,rid,ins):
    o1,o2=out[arm][1],out[arm][2]
    return o1.get(rid)==ins and o2.get(rid)==rc(ins)
stat=collections.defaultdict(lambda:[0,0,0])  # typ -> [x10res, redacted_exact among those, redacted_clean among those]
for rid,(typ,par,ins) in truth.items():
    if not isclean("x10",rid,ins):
        s=stat[typ]; s[0]+=1
        if isexact("redacted",rid,ins): s[1]+=1
        if isclean("redacted",rid,ins): s[2]+=1
print("x10 残存ペアに対する redacted の判定:")
for t in sorted(stat):
    r,e,c=stat[t]
    print(f"{t}: x10res={r}  redacted_exact={e} ({100*e/r:.1f}%)  redacted_残存なし={c} ({100*c/r:.1f}%)")
