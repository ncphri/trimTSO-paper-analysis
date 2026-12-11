#!/bin/bash
# drv55_real.sh — ext55 §2: 未使用実データ3ライブラリー（fp 済み入力＝ ext51/real_in・読み取りのみ）に
#   trimTSO を追加実走 → battery（run_eb1129.py verbatim・全アーム再集計）→ posclass55 → summary55
#   書き込み = work/ext55/ のみ
set -u
W=work/ext55
W51=work/ext51
PB=$W/bin/trimTSO
FAH2=work/ext43/work/TSO2H2.fa
EB=$W/scripts/run_eb1129.py
LOG=$W/logs/drv55_real.log
T=$W/times55_real.tsv
[ -s $T ] || printf 'sample\tstep\tsec\trc\n' > $T
SAMP="S20260320-T_S44_L001 S20260318-T_S42_L001 S20260299-U_S23_L001"
run(){ local tag=$1 s=$2; shift 2; local t0=$(date +%s); "$@" >> $LOG 2>&1; local rc=$?; local t1=$(date +%s)
       echo -e "$s\t$tag\t$((t1-t0))\t$rc" >> $T
       echo "[$(date '+%F %T')] $tag $s rc=$rc sec=$((t1-t0))" >> $LOG
       [ $rc -ne 0 ] && { echo "STEP_FAILED $tag $s" >> $LOG; return 1; }; return 0; }
for S in $SAMP; do
  F1=$W51/real_in/${S}_fp_R1.fastq.gz
  F2=$W51/real_in/${S}_fp_R2.fastq.gz
  [ -s $F1 ] && [ -s $F2 ] || { echo "INPUT_MISSING $S" >> $LOG; exit 1; }
  O=$W/out_real; mkdir -p $O
  R1=$O/${S}_trimTSO_R1.fastq.gz; R2=$O/${S}_trimTSO_R2.fastq.gz
  if [ ! -s $R1 ] || [ ! -s $R2 ]; then
    run trim_P $S $PB -i $F1 -I $F2 -o $O/p_t1 -O $O/p_t2 -s $O/p_ts -f $FAH2 -l 0 -r -p -t 4 || exit 1
    gzip -f $O/p_t1.fastq $O/p_t2.fastq $O/p_ts.fastq
    mv -f $O/p_t1.fastq.gz $R1; mv -f $O/p_t2.fastq.gz $R2; mv -f $O/p_ts.fastq.gz $O/${S}_trimTSO_ts.fastq.gz
    echo "[$(date '+%F %T')] GZIP_MOVE $S rc=$?" >> $LOG
  else
    echo "TRIM_SKIP $S trimTSO" >> $LOG
  fi
done
# battery: 全アーム（x10/x11 は 51・trimTSO は 55）を run_eb1129 で再集計
mkdir -p $W/battery
for S in $SAMP; do
  O51=$W51/out_real
  python3 $EB real_$S none:$O51/${S}_none_R1.fastq.gz:$O51/${S}_none_R2.fastq.gz \
    trimTSO:$W/out_real/${S}_trimTSO_R1.fastq.gz:$W/out_real/${S}_trimTSO_R2.fastq.gz \
    x10:$O51/${S}_x10_R1.fastq.gz:$O51/${S}_x10_R2.fastq.gz \
    x11:$O51/${S}_x11_R1.fastq.gz:$O51/${S}_x11_R2.fastq.gz \
    > $W/battery/real_${S}.tsv 2>&1
  echo "[$(date '+%F %T')] BATTERY $S rc=$?" >> $LOG
done
mkdir -p $W/out
python3 $W/scripts/posclass55.py > $W/logs/posclass55.out 2>&1
echo "[$(date '+%F %T')] POSCLASS55 rc=$?" >> $LOG
python3 $W/scripts/summary55.py > $W/logs/summary55.out 2>&1
echo "[$(date '+%F %T')] SUMMARY55 rc=$?" >> $LOG
echo DRV55_REAL_DONE >> $LOG
