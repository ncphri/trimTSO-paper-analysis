#!/bin/bash
# late70.sh — HCM11/HCM107 の trimTSO_RLB arm 完成後、sub1m 採点（全量は時間超過見込み・部分実測として正直記録）
set -u
W=work/ext70
mkdir -p $W/ctrlsub
for S in EXT_HCM11 EXT_HCM107; do
  # trimTSO_RLB 完成待ち（最大 3h）
  n=0
  while [ ! -s $W/out/${S}_trimTSO_RLB_R1.fastq.gz ] && [ $n -lt 360 ]; do sleep 30; n=$((n+1)); done
  [ -s $W/out/${S}_trimTSO_RLB_R1.fastq.gz ] || { echo "TIMEOUT $S trimTSO_RLB" >> $W/logs/late70.log; continue; }
  for A in none trimTSO trimTSO_RLB x10; do
    [ $A = none ] && { R1=$W/fp_in/${S}_fp_R1.fastq.gz; R2=$W/fp_in/${S}_fp_R2.fastq.gz; } || { R1=$W/out/${S}_${A}_R1.fastq.gz; R2=$W/out/${S}_${A}_R2.fastq.gz; }
    [ -s $R1 ] || continue
    O1=$W/ctrlsub/${S}_${A}_sub1m_R1.fastq.gz; O2=$W/ctrlsub/${S}_${A}_sub1m_R2.fastq.gz
    [ -s $O1 ] || { zcat $R1 | head -4000000 | gzip > $O1; zcat $R2 | head -4000000 | gzip > $O2; }
  done
  L=""
  for A in none trimTSO trimTSO_RLB x10; do
    O1=$W/ctrlsub/${S}_${A}_sub1m_R1.fastq.gz; [ -s $O1 ] && L="$L $A:$O1:$W/ctrlsub/${S}_${A}_sub1m_R2.fastq.gz"
  done
  python3 $W/scripts/run_eb1129_paper.py ${S}_sub1m $L > $W/score/eb1129_RLB_${S}_sub1m.tsv 2>>$W/logs/late70.log
  echo "RLBS $S rc=$?" >> $W/logs/late70.log
  python3 $W/scripts/run_eb1129.py ${S}_sub1m $L > $W/score/eb1129_our_${S}_sub1m.tsv 2>>$W/logs/late70.log
  echo "OURS $S rc=$?" >> $W/logs/late70.log
done
echo LATE70_DONE >> $W/logs/late70.log
