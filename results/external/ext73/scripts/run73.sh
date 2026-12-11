#!/bin/bash
# run73.sh — ext73 過剰トリム検証（長さ分布＋誤切断）全 12 mate ジョブ
set -u
cd work/ext73
FP=work/ext70/fp_in
O70=work/ext70/out
O71=work/ext71/out
: > logs/run73.log
j(){ local S=$1 M=$2; python3 scripts/pair73.py \
  "$FP/${S}_fp_${M}.fastq.gz" \
  "$O70/${S}_trimTSO_RLB_${M}.fastq.gz" \
  "$O71/${S}_x10_RLB_${M}.fastq.gz" \
  "$S" "$M" "work/${S}_${M}" \
  > "logs/${S}_${M}.out" 2> "logs/${S}_${M}.err"; echo "JOB $S $M rc=$? $(date +%T)" >> logs/run73.log; }
j EXT_HCM31 R1 & j EXT_HCM31 R2 &
j EXT_HCM107 R1 & j EXT_HCM107 R2 &
j EXT_HCM11 R1 & j EXT_HCM11 R2 &
j EXT_RVA100s R1 & j EXT_RVA13s R1 &
j CTRL_100sI R1 & j CTRL_100sI R2 &
j CTRL_13sI R1 & j CTRL_13sI R2 &
wait
cat work/*_len.tsv | awk 'NR==1 || $1!="sample"' > len/len73_all.tsv
cat work/*_cut.tsv | awk 'NR==1 || $1!="sample"' > cut/cut73_all.tsv
echo RUN73_ALL_DONE $(date +%T) >> logs/run73.log
