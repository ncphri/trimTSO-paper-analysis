#!/bin/bash
# drv70_base.sh — 配列選択非依存 arm: trimTSO / x10 / x11（全サンプル・開発対照 arm の実行行は公開版から削除）
set -u
W=work/ext70
LOG=$W/logs/run70.log
T=$W/times_run70.tsv
[ -s $T ] || printf 'step\tsample\tsec\trc\n' > $T
log(){ echo "[$(date '+%F %T')] $*" >> $LOG; }
timed(){ local tag=$1 s=$2; shift 2; local t0=$(date +%s); "$@" >> $LOG 2>&1; local rc=$?; local t1=$(date +%s)
  echo -e "$tag\t$s\t$((t1-t0))\t$rc" >> $T; log "$tag $s rc=$rc sec=$((t1-t0))"; [ $rc -ne 0 ] && return 1; return 0; }
PB=$W/bin/trimTSO
FAH2=$W/fa/TSO2H2.fa; FA2=$W/fa/TSO2.fa
TSOF=AAGCAGTGGTATCAACGCAGAGTACATGGG
TSOR=CCCATGTACTCTGCGTTGATACCACTGCTT
TSOF25=AAGCAGTGGTATCAACGCAGAGTAC
P25R=GTACTCTGCGTTGATACCACTGCTT

trim_pair(){ local S=$1 A=$2 BIN=$3 FA=$4
  local O1=$W/out/${S}_${A}_R1.fastq.gz O2=$W/out/${S}_${A}_R2.fastq.gz TS=$W/out/${S}_${A}_ts.fastq.gz
  [ -s $O1 ] && { log "TRIM_SKIP $S $A"; return 0; }
  mkdir -p $W/work/${S}_${A}
  timed trim_$A $S $BIN -i $W/fp_in/${S}_fp_R1.fastq.gz -I $W/fp_in/${S}_fp_R2.fastq.gz \
    -o $W/work/${S}_${A}/t1 -O $W/work/${S}_${A}/t2 -s $W/work/${S}_${A}/ts -f $FA -l 0 -r -p -t 4 || return 1
  gzip -f $W/work/${S}_${A}/t1.fastq $W/work/${S}_${A}/t2.fastq $W/work/${S}_${A}/ts.fastq && \
  mv -f $W/work/${S}_${A}/t1.fastq.gz $O1 && mv -f $W/work/${S}_${A}/t2.fastq.gz $O2 && mv -f $W/work/${S}_${A}/ts.fastq.gz $TS && log "TRIM_MOVED $S $A"; }
trim_single(){ local S=$1 A=$2 BIN=$3 FA=$4
  local O1=$W/out/${S}_${A}_R1.fastq.gz
  [ -s $O1 ] && { log "TRIM_SKIP $S $A"; return 0; }
  mkdir -p $W/work/${S}_${A}
  timed trim_$A $S $BIN -i $W/fp_in/${S}_fp_R1.fastq.gz -o $W/work/${S}_${A}/t1 -f $FA -l 0 -r -p -t 4 || return 1
  gzip -f $W/work/${S}_${A}/t1.fastq && mv -f $W/work/${S}_${A}/t1.fastq.gz $O1 && log "TRIM_MOVED $S $A"; }
x_pair(){ local S=$1 X=$2
  local O1=$W/out/${S}_${X}_R1.fastq.gz O2=$W/out/${S}_${X}_R2.fastq.gz
  [ -s $O1 ] && { log "X_SKIP $S $X"; return 0; }
  local O=13; local E=0.1
  [ $X = x11 ] && { O=10; E=0.05; }
  timed trim_$X $S cutadapt -j 4 -O $O -e $E -n 3 \
    -g X${TSOF} -g X${TSOR} -g X${TSOF25} -G X${TSOF} -G X${TSOR} -G X${TSOF25} \
    -a ${TSOR}X -a ${TSOF}X -a ${P25R}X -A ${TSOR}X -A ${TSOF}X -A ${P25R}X \
    --quiet -o $O1 -p $O2 $W/fp_in/${S}_fp_R1.fastq.gz $W/fp_in/${S}_fp_R2.fastq.gz; }
x_single(){ local S=$1 X=$2
  local O1=$W/out/${S}_${X}_R1.fastq.gz
  [ -s $O1 ] && { log "X_SKIP $S $X"; return 0; }
  local O=13; local E=0.1
  [ $X = x11 ] && { O=10; E=0.05; }
  timed trim_$X $S cutadapt -j 4 -O $O -e $E -n 3 \
    -g X${TSOF} -g X${TSOR} -g X${TSOF25} \
    -a ${TSOR}X -a ${TSOF}X -a ${P25R}X \
    --quiet -o $O1 $W/fp_in/${S}_fp_R1.fastq.gz; }

log PHASE_C1_START
(
 trim_pair EXT_HCM31 trimTSO $PB $FAH2
 x_pair EXT_HCM31 x10; x_pair EXT_HCM31 x11
 trim_single EXT_RVA100s trimTSO $PB $FAH2
 x_single EXT_RVA100s x10; x_single EXT_RVA100s x11
) &
(
 trim_pair CTRL_100sI trimTSO $PB $FAH2
 x_pair CTRL_100sI x10; x_pair CTRL_100sI x11
 trim_single EXT_RVA13s trimTSO $PB $FAH2
 x_single EXT_RVA13s x10; x_single EXT_RVA13s x11
) &
(
 trim_pair EXT_HCM107 trimTSO $PB $FAH2
 x_pair EXT_HCM107 x10; x_pair EXT_HCM107 x11
) &
(
 trim_pair EXT_HCM11 trimTSO $PB $FAH2
 x_pair EXT_HCM11 x10; x_pair EXT_HCM11 x11
 trim_pair CTRL_13sI trimTSO $PB $FAH2
 x_pair CTRL_13sI x10; x_pair CTRL_13sI x11
) &
wait
log PHASE_C1_DONE
echo BASE_ARMS_DONE >> $LOG
