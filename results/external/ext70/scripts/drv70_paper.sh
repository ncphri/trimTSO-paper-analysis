#!/bin/bash
# drv70_paper.sh — サンプル別判定に基づく論文配列 arm（全 9N サンプル RLB 優位・NEB 併記は HCM31/RVA100s）
set -u
W=work/ext70
LOG=$W/logs/run70.log
T=$W/times_run70.tsv
log(){ echo "[$(date '+%F %T')] $*" >> $LOG; }
timed(){ local tag=$1 s=$2; shift 2; local t0=$(date +%s); "$@" >> $LOG 2>&1; local rc=$?; local t1=$(date +%s)
  echo -e "$tag\t$s\t$((t1-t0))\t$rc" >> $T; log "$tag $s rc=$rc sec=$((t1-t0))"; [ $rc -ne 0 ] && return 1; return 0; }
PB=$W/bin/trimTSO
FARLB=$W/fa/TSO2H2_paperRLB.fa; FANEB=$W/fa/TSO2H2_paperNEB.fa
trim_pair(){ local S=$1 A=$2 FA=$3
  local O1=$W/out/${S}_${A}_R1.fastq.gz O2=$W/out/${S}_${A}_R2.fastq.gz TS=$W/out/${S}_${A}_ts.fastq.gz
  [ -s $O1 ] && { log "TRIM_SKIP $S $A"; return 0; }
  mkdir -p $W/work/${S}_${A}
  timed trim_$A $S $PB -i $W/fp_in/${S}_fp_R1.fastq.gz -I $W/fp_in/${S}_fp_R2.fastq.gz \
    -o $W/work/${S}_${A}/t1 -O $W/work/${S}_${A}/t2 -s $W/work/${S}_${A}/ts -f $FA -l 0 -r -p -t 4 || return 1
  gzip -f $W/work/${S}_${A}/t1.fastq $W/work/${S}_${A}/t2.fastq $W/work/${S}_${A}/ts.fastq && \
  mv -f $W/work/${S}_${A}/t1.fastq.gz $O1 && mv -f $W/work/${S}_${A}/t2.fastq.gz $O2 && mv -f $W/work/${S}_${A}/ts.fastq.gz $TS && log "TRIM_MOVED $S $A"; }
trim_single(){ local S=$1 A=$2 FA=$3
  local O1=$W/out/${S}_${A}_R1.fastq.gz
  [ -s $O1 ] && { log "TRIM_SKIP $S $A"; return 0; }
  mkdir -p $W/work/${S}_${A}
  timed trim_$A $S $PB -i $W/fp_in/${S}_fp_R1.fastq.gz -o $W/work/${S}_${A}/t1 -f $FA -l 0 -r -p -t 4 || return 1
  gzip -f $W/work/${S}_${A}/t1.fastq && mv -f $W/work/${S}_${A}/t1.fastq.gz $O1 && log "TRIM_MOVED $S $A"; }
log PHASE_C2_START
# 依存非 arm（base）の完了待ちなし: 各 lane は base の同名サンプル arm と競合しないよう論文 arm のみ
(
 trim_pair EXT_HCM31 trimTSO_RLB $FARLB
 trim_pair EXT_HCM31 trimTSO_NEB $FANEB
) &
(
 trim_single EXT_RVA100s trimTSO_RLB $FARLB
 trim_single EXT_RVA100s trimTSO_NEB $FANEB
) &
(
 trim_pair EXT_HCM107 trimTSO_RLB $FARLB
 trim_pair EXT_HCM11 trimTSO_RLB $FARLB
) &
(
 trim_single EXT_RVA13s trimTSO_RLB $FARLB
 trim_pair CTRL_100sI trimTSO_RLB $FARLB
 trim_pair CTRL_13sI trimTSO_RLB $FARLB
) &
wait
log PHASE_C2_DONE
echo PAPER_ARMS_DONE >> $LOG
