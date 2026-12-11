#!/bin/bash
# c33_arm.sh — ext33: poolJ × 3 アーム（none/x7/x10）トリム実走
# none/x7 = c19_arm.sh と同一 recipe・x10 = work/ext24/scripts/x10.sh（md5 ベースライン照合済み）
# 用法: c33_arm.sh <POOL名>
set -u
B=work/ext33
POOL=${1:-poolJ}
TSOF_FA=/tmp/syn7/TSO2.fa
TSOF_S=AAGCAGTGGTATCAACGCAGAGTACATGGG
TSOR_S=CCCATGTACTCTGCGTTGATACCACTGCTT
IN1=$B/$POOL/SYN_${POOL}_R1.fastq.gz
IN2=$B/$POOL/SYN_${POOL}_R2.fastq.gz
D=$B/trims/$POOL; mkdir -p $D
LOG=$B/trim33_${POOL}.log
: > $LOG
for ARM in none x7 x10; do
  R1=$D/SYN_${POOL}_${ARM}_R1.fastq.gz
  R2=$D/SYN_${POOL}_${ARM}_R2.fastq.gz
  if [ -s $R1 ] && [ -s $R2 ]; then echo "TRIM_SKIP $POOL $ARM" >>$LOG; continue; fi
  T0=$(date +%s)
  case $ARM in
    none)
      cp $IN1 $R1; cp $IN2 $R2; rc=$? ;;
    x7)
      cutadapt -j 4 -O 13 -e 0.1 -n 3 \
        -g X${TSOF_S} -g X${TSOR_S} -G X${TSOF_S} -G X${TSOR_S} \
        -a ${TSOR_S}X -a ${TSOF_S}X -A ${TSOR_S}X -A ${TSOF_S}X \
        -o $R1 -p $R2 $IN1 $IN2 > $D/x7.trimlog 2>&1
      rc=$? ;;
    x10)
      bash work/ext24/scripts/x10.sh $IN1 $IN2 $R1 $R2 > $D/x10.trimlog 2>&1
      rc=$? ;;
  esac
  T1=$(date +%s)
  echo "TRIM $POOL $ARM rc=$rc sec=$((T1-T0))" >>$LOG
  [ $rc -ne 0 ] && { echo "TRIM_FAILED $POOL $ARM" >>$LOG; cat $LOG; exit 1; }
done
echo ARM33_DONE >>$LOG
cat $LOG
