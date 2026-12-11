#!/bin/bash
# drv60_pool.sh — ext60 Phase D: poolJ/poolJ2/poolJ3 公開アーム trim 実走
#   arms = none / trimTSO(TSO2H2) / x10 / x11（開発対照アームは 2026-12-11 公開版から削除）
#   recipe = drv51/drv58 verbatim（trimTSO -l 0 -r -p -t 4・x10/x11 = ext24/38 recipe）
# 書き込み = work/ext60/ のみ。既存領域は参照のみ。
set -u
W=work/ext60
PB=$W/bin/trimTSO
FAH2=$W/fa/TSO2H2.fa
X10=$W/scripts/x10.sh; X11=$W/scripts/x11.sh
LOG=$W/logs/drv60_pool.log; T=$W/times60.tsv
: > $LOG; [ -s $T ] || printf 'pool\tarm\tsec\trc\n' > $T
run(){ local tag=$1 s=$2; shift 2; local t0=$(date +%s); "$@" >> $LOG 2>&1; local rc=$?; local t1=$(date +%s)
  echo -e "$s\t$tag\t$((t1-t0))\t$rc" >> $T; echo "[$(date '+%F %T')] TRIM $s $tag rc=$rc sec=$((t1-t0))" >> $LOG
  [ $rc -ne 0 ] && { echo "TRIM_FAILED $s $tag" >> $LOG; return 1; }; return 0; }

for POOL in poolJ poolJ2 poolJ3; do
  IN1=$W/$POOL/SYN_${POOL}_R1.fastq.gz
  IN2=$W/$POOL/SYN_${POOL}_R2.fastq.gz
  D=$W/trims/$POOL; mkdir -p $D
  for ARM in none trimTSO x10 x11; do
    R1=$D/SYN_${POOL}_${ARM}_R1.fastq.gz
    R2=$D/SYN_${POOL}_${ARM}_R2.fastq.gz
    if [ -s $R1 ] && [ -s $R2 ]; then echo "TRIM_SKIP $POOL $ARM" >> $LOG; continue; fi
    case $ARM in
      none) run none $POOL cp $IN1 $R1; rc=$?; run none2 $POOL cp $IN2 $R2; rc=$? ;;
      trimTSO) run trimTSO $POOL $PB -i $IN1 -I $IN2 -o $D/trimTSO_t1 -O $D/trimTSO_t2 -s $D/trimTSO_ts -f $FAH2 -l 0 -r -p -t 4 || exit 1
            gzip -f $D/trimTSO_t1.fastq $D/trimTSO_t2.fastq $D/trimTSO_ts.fastq
            mv -f $D/trimTSO_t1.fastq.gz $R1; mv -f $D/trimTSO_t2.fastq.gz $R2; mv -f $D/trimTSO_ts.fastq.gz $D/SYN_${POOL}_trimTSO_ts.fastq.gz ;;
      x10)  run x10 $POOL bash $X10 $IN1 $IN2 $R1 $R2 || exit 1 ;;
      x11)  run x11 $POOL bash $X11 $IN1 $IN2 $R1 $R2 || exit 1 ;;
    esac
  done
done
echo DRV60_POOL_DONE >> $LOG
