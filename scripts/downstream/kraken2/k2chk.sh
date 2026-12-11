#!/bin/bash
# k2chk.sh — C_S13 none fp 入力の kraken2 再分類（あり版 step5 パラメータ verbatim）＋
# NODE_2（MH590571.1 領域 contig）と OQ 領域（AutoRef 1867-2253）を覆うリードの分類突合
# 書き込み: work/ext10/k2chk のみ（終了後削除）
set -u
BASE=work/ext10
IN=/tmp/tsoreal2/in
IMG=ngye/pafum:2.2.3b
VOL="-v /home/ngsuser/DB:/DB -v /tmp:/tmp"
K2DB=/DB/kraken2-db/k2_pluspf_20260226
THREADS=4
S=S20260289-C_S13_L001
mkdir -p $BASE/k2chk
cp $IN/${S}_fp_R1.fastq.gz $BASE/k2chk/R1.fastq.gz
cp $IN/${S}_fp_R2.fastq.gz $BASE/k2chk/R2.fastq.gz
docker run --rm $VOL --entrypoint sh $IMG -c "
  cd $BASE/k2chk && source activate pafum-env 2>/dev/null
  gunzip -f R1.fastq.gz R2.fastq.gz
  /opt/conda/envs/pafum-env/bin/kraken2 --db $K2DB --confidence 0.05 --threads $THREADS \
    --output kraken2_output.txt --report kraken2_report.txt --memory-mapping \
    --paired R1.fastq R2.fastq > kraken2.log 2>&1
  echo \"kraken2 rc=\$?\"
"
# NODE_2 fasta 抽出（none contig から）
python3 - <<'PYEOF'
import os
cf = "work/ext10/runs/S20260289-C_S13_L001__none/S20260289-C_S13_L001_none_contigs.fasta"
seq=None; cur=False; buf=[]
for ln in open(cf):
    if ln.startswith(">"):
        if cur: break
        if ln[1:].startswith("NODE_2_"): cur=True
    elif cur: buf.append(ln.strip())
open("work/ext10/k2chk/node2_none.fasta","w").write(">NODE2\n"+"\n".join(buf)+"\n")
print("NODE2 len:", sum(len(x) for x in buf))
PYEOF
docker run --rm $VOL --entrypoint sh $IMG -c "
  cd $BASE/k2chk && source activate pafum-env 2>/dev/null
  /opt/conda/envs/pafum-env/bin/bwa index node2_none.fasta >/dev/null 2>&1
  /opt/conda/envs/pafum-env/bin/bwa mem -Y -t $THREADS node2_none.fasta R1.fastq R2.fastq 2> /dev/null | \
    /opt/conda/envs/pafum-env/bin/samtools view -bS - | \
    /opt/conda/envs/pafum-env/bin/samtools sort -@ $THREADS -o node2.bam -
  /opt/conda/envs/pafum-env/bin/samtools view node2.bam | awk '{print \$1}' | sort -u > node2_ids.txt
  echo \"node2 mapped reads=\$(wc -l < node2_ids.txt)\"
  cp work/ext10/ref/${S}_AutoRef.fa ref_q.fa
  /opt/conda/envs/pafum-env/bin/bwa index ref_q.fa >/dev/null 2>&1
  /opt/conda/envs/pafum-env/bin/bwa mem -Y -t $THREADS ref_q.fa R1.fastq R2.fastq 2> /dev/null | \
    /opt/conda/envs/pafum-env/bin/samtools view -bS - | \
    /opt/conda/envs/pafum-env/bin/samtools sort -@ $THREADS -o oq.bam -
  /opt/conda/envs/pafum-env/bin/samtools view oq.bam | awk '\$4>=1867 && \$4<=2253 {print \$1}' | sort -u > oq_ids.txt
  echo \"oq mapped reads=\$(wc -l < oq_ids.txt)\"
"
# 突合: NODE_2 / OQ 領域リードの kraken2 分類分布（taxid→kraken2 report の名前で補う）
python3 - <<'PYEOF'
import os
BASE="work/ext10/k2chk"
# taxid → 名前（kraken2 report から）
names={}
for ln in open(os.path.join(BASE,"kraken2_report.txt")):
    p=ln.split("\t")
    if len(p)>=6:
        tid=p[4].strip() if p[3].strip() in ("U","R","R1","D","K","P","C","O","F","T","B","G","S","-") else p[3].strip()
        nm=p[5].strip()
        if tid.isdigit(): names[tid]=nm
def dist(tag):
    f=os.path.join(BASE, tag+"_ids.txt")
    ids=set(l.strip() for l in open(f) if l.strip())
    tax={}
    for ln in open(os.path.join(BASE,"kraken2_output.txt")):
        p=ln.split("\t")
        rid=p[1].strip()
        if rid in ids:
            tid=p[4].split("|")[0].strip()
            tax[tid]=tax.get(tid,0)+1
    print("== "+tag+" 分類分布（taxid / リード数 / kraken2 名）・対象リード "+str(len(ids)))
    for k,v in sorted(tax.items(), key=lambda x:-x[1])[:12]:
        print("  "+k+"  "+str(v)+"  "+names.get(k,""))
    print("  classified_ids:", sum(tax.values()), "/", len(ids))
dist("node2")
dist("oq")
PYEOF
rm -rf $BASE/k2chk
echo K2CHK_DONE
