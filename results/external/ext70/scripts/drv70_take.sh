#!/bin/bash
# drv70_take.sh — base/paper レーン引き継ぎ: 稼働中 trim の後始末＋残 arm 並列実行
set -u
W=work/ext70
LOG=$W/logs/run70.log
T=$W/times_run70.tsv
log(){ echo "[$(date '+%F %T')] $*" >> $LOG; }
PB=$W/bin/trimTSO
FAH2=$W/fa/TSO2H2.fa; FARLB=$W/fa/TSO2H2_paperRLB.fa; FA2=$W/fa/TSO2.fa

finish(){ local pid=$1 S=$2 A=$3
  while kill -0 $pid 2>/dev/null; do sleep 20; done
  local d=$W/work/${S}_${A}
  if [ -s $d/t1.fastq ]; then
    gzip -f $d/t1.fastq $d/t2.fastq $d/ts.fastq 2>/dev/null
    mv -f $d/t1.fastq.gz $W/out/${S}_${A}_R1.fastq.gz
    mv -f $d/t2.fastq.gz $W/out/${S}_${A}_R2.fastq.gz
    mv -f $d/ts.fastq.gz $W/out/${S}_${A}_ts.fastq.gz
    log "TAKE_MOVED $S $A (from pid $pid)"
  else log "TAKE_MISSING $S $A pid=$pid"; fi; }


# 残 arm（並列レーン）
trim_pair(){ local S=$1 A=$2 BIN=$3 FA=$4
  local O1=$W/out/${S}_${A}_R1.fastq.gz O2=$W/out/${S}_${A}_R2.fastq.gz TS=$W/out/${S}_${A}_ts.fastq.gz
  [ -s $O1 ] && { log "TRIM_SKIP $S $A"; return 0; }
  mkdir -p $W/work/${S}_${A}
  local t0=$(date +%s)
  $BIN -i $W/fp_in/${S}_fp_R1.fastq.gz -I $W/fp_in/${S}_fp_R2.fastq.gz \
    -o $W/work/${S}_${A}/t1 -O $W/work/${S}_${A}/t2 -s $W/work/${S}_${A}/ts -f $FA -l 0 -r -p -t 4 >> $LOG 2>&1
  local rc=$?; local t1=$(date +%s)
  echo -e "trim_$A\t$S\t$((t1-t0))\t$rc" >> $T; log "trim_$A $S rc=$rc sec=$((t1-t0)) (take)"
  [ $rc -ne 0 ] && return 1
  gzip -f $W/work/${S}_${A}/t1.fastq $W/work/${S}_${A}/t2.fastq $W/work/${S}_${A}/ts.fastq && \
  mv -f $W/work/${S}_${A}/t1.fastq.gz $O1 && mv -f $W/work/${S}_${A}/t2.fastq.gz $O2 && mv -f $W/work/${S}_${A}/ts.fastq.gz $TS && log "TRIM_MOVED $S $A"; }
x_pair(){ local S=$1 X=$2
  local O1=$W/out/${S}_${X}_R1.fastq.gz O2=$W/out/${S}_${X}_R2.fastq.gz
  [ -s $O1 ] && { log "X_SKIP $S $X"; return 0; }
  local O=13; local E=0.1
  [ $X = x11 ] && { O=10; E=0.05; }
  local t0=$(date +%s)
  cutadapt -j 4 -O $O -e $E -n 3 \
    -g XAAGCAGTGGTATCAACGCAGAGTACATGGG -g XCCCATGTACTCTGCGTTGATACCACTGCTT -g XAAGCAGTGGTATCAACGCAGAGTAC \
    -G XAAGCAGTGGTATCAACGCAGAGTACATGGG -G XCCCATGTACTCTGCGTTGATACCACTGCTT -G XAAGCAGTGGTATCAACGCAGAGTAC \
    -a CCCATGTACTCTGCGTTGATACCACTGCTTX -a AAGCAGTGGTATCAACGCAGAGTACATGGGX -a GTACTCTGCGTTGATACCACTGCTTX \
    -ACCCATGTACTCTGCGTTGATACCACTGCTTX -AAAGCAGTGGTATCAACGCAGAGTACATGGGX -AGTACTCTGCGTTGATACCACTGCTTX \
    --quiet -o $O1 -p $O2 $W/fp_in/${S}_fp_R1.fastq.gz $W/fp_in/${S}_fp_R2.fastq.gz >> $LOG 2>&1
  local rc=$?; local t1=$(date +%s)
  echo -e "trim_$X\t$S\t$((t1-t0))\t$rc" >> $T; log "trim_$X $S rc=$rc (take)"; }

(
  finish 4489 EXT_HCM107 trimTSO_RLB
  finish 4833 EXT_HCM107 trimTSO
) &
(
  finish 4832 EXT_HCM11 trimTSO
  trim_pair EXT_HCM11 trimTSO_RLB $PB $FARLB
) &
(
  trim_pair CTRL_13sI trimTSO $PB $FAH2
  x_pair CTRL_13sI x10
  x_pair CTRL_13sI x11
) &
wait
log TAKE_ALL_DONE
md5sum $W/out/* > $W/out_md5.txt 2>/dev/null
grep -q BASE_ARMS_DONE $LOG || echo BASE_ARMS_DONE >> $LOG
grep -q PAPER_ARMS_DONE $LOG || echo PAPER_ARMS_DONE >> $LOG
echo TAKE_DONE >> $LOG
