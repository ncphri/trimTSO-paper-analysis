#!/bin/bash
# drv55_pool.sh — ext55 §1: 別 seed poolJ2/poolJ3（ext51 生成・読み取りのみ）に trimTSO を追加実走
#   書き込み = work/ext55/ のみ
set -u
W=work/ext55
W51=work/ext51
PB=$W/bin/trimTSO
FAH2=work/ext43/work/TSO2H2.fa
LOG=$W/logs/drv55_pool.log
T=$W/times55_pool.tsv
[ -s $T ] || printf 'pool\tarm\tsec\trc\n' > $T
for POOL in poolJ2 poolJ3; do
  IN1=$W51/$POOL/SYN_${POOL}_R1.fastq.gz
  IN2=$W51/$POOL/SYN_${POOL}_R2.fastq.gz
  [ -s $IN1 ] && [ -s $IN2 ] || { echo "INPUT_MISSING $POOL" >> $LOG; exit 1; }
  D=$W/trims/$POOL; mkdir -p $D
  R1=$D/SYN_${POOL}_trimTSO_R1.fastq.gz
  R2=$D/SYN_${POOL}_trimTSO_R2.fastq.gz
  if [ -s $R1 ] && [ -s $R2 ]; then echo "TRIM_SKIP $POOL trimTSO" >> $LOG; continue; fi
  T0=$(date +%s)
  $PB -i $IN1 -I $IN2 -o $D/trimTSO_t1 -O $D/trimTSO_t2 -s $D/trimTSO_ts -f $FAH2 -l 0 -r -p -t 4 > $D/trimTSO.trimlog 2>&1
  rc=$?
  [ $rc = 0 ] && gzip -f $D/trimTSO_t1.fastq $D/trimTSO_t2.fastq $D/trimTSO_ts.fastq
  [ $rc = 0 ] && mv -f $D/trimTSO_t1.fastq.gz $R1 && mv -f $D/trimTSO_t2.fastq.gz $R2 && mv -f $D/trimTSO_ts.fastq.gz $D/SYN_${POOL}_trimTSO_ts.fastq.gz
  T1=$(date +%s)
  echo -e "$POOL\ttrimTSO\t$((T1-T0))\t$rc" >> $T
  echo "[$(date '+%F %T')] TRIM $POOL trimTSO rc=$rc sec=$((T1-T0))" >> $LOG
  [ $rc -ne 0 ] && { echo "TRIM_FAILED $POOL trimTSO" >> $LOG; exit 1; }
done
echo DRV55_POOL_DONE >> $LOG
