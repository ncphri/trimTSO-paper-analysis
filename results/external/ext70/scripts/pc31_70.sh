#!/bin/bash
# pc31_70.sh — EXT_HCM31 posclass（our+RLB 窓・none/trimTSO/trimTSO_RLB/redacted/x10）
set -u
W=work/ext70
for A in none trimTSO trimTSO_RLB redacted x10; do
  [ $A = none ] && { R1=$W/fp_in/EXT_HCM31_fp_R1.fastq.gz; R2=$W/fp_in/EXT_HCM31_fp_R2.fastq.gz; } || { R1=$W/out/EXT_HCM31_${A}_R1.fastq.gz; R2=$W/out/EXT_HCM31_${A}_R2.fastq.gz; }
  [ -s $R1 ] || continue
  python3 $W/scripts/posclass62.py EXT_HCM31 $A $R1 $R2 $W/out/posclass/pc70_EXT_HCM31_${A}_our.tsv >> $W/logs/pc31.log 2>&1
  echo "PC31 our $A rc=$?" >> $W/logs/pc31.log
  python3 $W/scripts/posclass_paper.py EXT_HCM31 $A $R1 $R2 $W/out/posclass/pc70_EXT_HCM31_${A}_RLB.tsv >> $W/logs/pc31.log 2>&1
  echo "PC31 RLB $A rc=$?" >> $W/logs/pc31.log
done
python3 $W/scripts/posclass_paperNEB.py EXT_HCM31 trimTSO_NEB $W/out/EXT_HCM31_trimTSO_NEB_R1.fastq.gz $W/out/EXT_HCM31_trimTSO_NEB_R2.fastq.gz $W/out/posclass/pc70_EXT_HCM31_trimTSO_NEB_NEB.tsv >> $W/logs/pc31.log 2>&1
echo "PC31 NEB trimTSO_NEB rc=$?" >> $W/logs/pc31.log
python3 $W/scripts/posclass_paper.py EXT_HCM31 trimTSO_NEB $W/out/EXT_HCM31_trimTSO_NEB_R1.fastq.gz $W/out/EXT_HCM31_trimTSO_NEB_R2.fastq.gz $W/out/posclass/pc70_EXT_HCM31_trimTSO_NEB_RLB.tsv >> $W/logs/pc31.log 2>&1
echo "PC31 RLB trimTSO_NEB rc=$?" >> $W/logs/pc31.log
echo PC31_DONE >> $W/logs/pc31.log
