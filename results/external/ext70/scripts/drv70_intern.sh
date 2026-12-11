#!/bin/bash
# drv70_intern.sh — 内部 PaFuM2 データ（230327 3 ラン）に論文配列 arm を通す（配列優劣の実測）
set -u
W=work/ext70
LOG=$W/logs/intern70.log
T=$W/times_intern70.tsv
[ -s $T ] || printf 'step\tsample\tsec\trc\n' > $T
log(){ echo "[$(date '+%F %T')] $*" >> $LOG; }
timed(){ local tag=$1 s=$2; shift 2; local t0=$(date +%s); "$@" >> $LOG 2>&1; local rc=$?; local t1=$(date +%s)
  echo -e "$tag\t$s\t$((t1-t0))\t$rc" >> $T; log "$tag $s rc=$rc sec=$((t1-t0))"; [ $rc -ne 0 ] && return 1; return 0; }
PB=$W/bin/trimTSO
FARLB=$W/fa/TSO2H2_paperRLB.fa
D23=/home/ngsuser/Documents/230327Fastq
mkdir -p $W/intern/in $W/intern/out $W/intern/work $W/intern/score
for S in 20220010_S2 20220011_S3 20220012_S4; do
  R1=$D23/${S}_L001_R1_001.fastq.gz; R2=$D23/${S}_L001_R2_001.fastq.gz
  O1=$W/intern/out/${S}_trimTSO_RLB_R1.fastq.gz; O2=$W/intern/out/${S}_trimTSO_RLB_R2.fastq.gz; TS=$W/intern/out/${S}_trimTSO_RLB_ts.fastq.gz
  if [ ! -s $O1 ]; then
    mkdir -p $W/intern/work/$S
    timed trim_trimTSO_RLB $S $PB -i $R1 -I $R2 -o $W/intern/work/$S/t1 -O $W/intern/work/$S/t2 -s $W/intern/work/$S/ts -f $FARLB -l 0 -r -p -t 4 || continue
    gzip -f $W/intern/work/$S/t1.fastq $W/intern/work/$S/t2.fastq $W/intern/work/$S/ts.fastq
    mv -f $W/intern/work/$S/t1.fastq.gz $O1; mv -f $W/intern/work/$S/t2.fastq.gz $O2; mv -f $W/intern/work/$S/ts.fastq.gz $TS
    log "MOVED $S"
  fi
done
# 採点: 内部 none=raw 自体（fastp 前）ではなく、raw を none として RLB 窓＋我々窓で res13 を測る（raw は gz なので run_eb1129 は gz 対応）
for S in 20220010_S2 20220011_S3 20220012_S4; do
  python3 $W/scripts/run_eb1129_paper.py INT_$S none:$D23/${S}_L001_R1_001.fastq.gz:$D23/${S}_L001_R2_001.fastq.gz trimTSO_RLB:$W/intern/out/${S}_trimTSO_RLB_R1.fastq.gz:$W/intern/out/${S}_trimTSO_RLB_R2.fastq.gz > $W/intern/score/ebRLB_$S.tsv 2>>$LOG
  log "EBRLB $S rc=$?"
  python3 $W/scripts/run_eb1129.py INT_$S none:$D23/${S}_L001_R1_001.fastq.gz:$D23/${S}_L001_R2_001.fastq.gz trimTSO_RLB:$W/intern/out/${S}_trimTSO_RLB_R1.fastq.gz:$W/intern/out/${S}_trimTSO_RLB_R2.fastq.gz > $W/intern/score/ebOUR_$S.tsv 2>>$LOG
  log "EBOUR $S rc=$?"
done
echo INTERN_DONE >> $LOG
