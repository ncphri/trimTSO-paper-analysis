#!/bin/bash
# ctrlsub70.sh — CTRL 2 本は首 1,000,000 ペア部分サンプルで res13 採点（全量 5h+ 見込みのため・正直記録）
set -u
W=work/ext70
mkdir -p $W/ctrlsub
for S in CTRL_100sI CTRL_13sI; do
  for A in none trimTSO trimTSO_RLB trimTSO_NEB x10; do
    [ $A = none ] && { R1=$W/fp_in/${S}_fp_R1.fastq.gz; R2=$W/fp_in/${S}_fp_R2.fastq.gz; } || { R1=$W/out/${S}_${A}_R1.fastq.gz; R2=$W/out/${S}_${A}_R2.fastq.gz; }
    [ -s $R1 ] || continue
    O1=$W/ctrlsub/${S}_${A}_sub1m_R1.fastq.gz; O2=$W/ctrlsub/${S}_${A}_sub1m_R2.fastq.gz
    [ -s $O1 ] || { zcat $R1 | head -4000000 | gzip > $O1; zcat $R2 | head -4000000 | gzip > $O2; }
  done
  L=""
  for A in none trimTSO trimTSO_RLB trimTSO_NEB x10; do
    O1=$W/ctrlsub/${S}_${A}_sub1m_R1.fastq.gz; [ -s $O1 ] && L="$L $A:$O1:$W/ctrlsub/${S}_${A}_sub1m_R2.fastq.gz"
  done
  python3 $W/scripts/run_eb1129.py ${S}_sub1m $L > $W/score/eb1129_our_${S}_sub1m.tsv 2>>$W/logs/ctrlsub.log
  echo "OURS $S rc=$?" >> $W/logs/ctrlsub.log
  python3 $W/scripts/run_eb1129_paper.py ${S}_sub1m $L > $W/score/eb1129_RLB_${S}_sub1m.tsv 2>>$W/logs/ctrlsub.log
  echo "RLBS $S rc=$?" >> $W/logs/ctrlsub.log
done
echo CTRLSUB_DONE >> $W/logs/ctrlsub.log
