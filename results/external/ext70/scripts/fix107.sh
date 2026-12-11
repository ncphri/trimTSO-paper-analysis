#!/bin/bash
# fix107.sh — HCM107 sub1m の R2 部分サンプル作成＋ RLB/our 再採点（trimTSO 含む）
set -u
W=work/ext70
mkdir -p $W/ctrlsub
L=""
for A in none trimTSO trimTSO_RLB x10; do
  if [ $A = none ]; then R1=$W/fp_in/EXT_HCM107_fp_R1.fastq.gz; R2=$W/fp_in/EXT_HCM107_fp_R2.fastq.gz
  else R1=$W/out/EXT_HCM107_${A}_R1.fastq.gz; R2=$W/out/EXT_HCM107_${A}_R2.fastq.gz; fi
  [ -s $R1 ] && [ -s $R2 ] || continue
  O1=$W/ctrlsub/EXT_HCM107_${A}_sub1m_R1.fastq.gz
  O2=$W/ctrlsub/EXT_HCM107_${A}_sub1m_R2.fastq.gz
  [ -s $O1 ] || { zcat $R1 | head -4000000 | gzip > $O1; }
  [ -s $O2 ] || { zcat $R2 | head -4000000 | gzip > $O2; }
  L="$L $A:$O1:$O2"
done
python3 $W/scripts/run_eb1129_paper.py EXT_HCM107_sub1m $L > $W/score/eb1129_RLB_EXT_HCM107_sub1m.tsv 2>>$W/logs/late70.log
echo "RLB107b rc=$?" >> $W/logs/late70.log
python3 $W/scripts/run_eb1129.py EXT_HCM107_sub1m $L > $W/score/eb1129_our_EXT_HCM107_sub1m.tsv 2>>$W/logs/late70.log
echo "OUR107b rc=$?" >> $W/logs/late70.log
