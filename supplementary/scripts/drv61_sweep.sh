#!/bin/bash
# drv61_sweep.sh — ext61 Phase1: x10 本番 recipe の -O だけを 5..13 に振る（単段・cutadapt 4.4）
#   入力 = work/ext59/in/${S}_fp_R{1,2}.fastq.gz（59 再構築・raw から md5/ペア数 記録値一致済み・参照のみ）
#   書き込み = work/ext61/ のみ
set -u
W=work/ext61
REF=work/ext59
LOG=$W/logs/sweep.log
T=$W/times_sweep.tsv
[ -s "$T" ] || printf 'step\tsample\tO\tsec\trc\n' > "$T"
log(){ echo "[$(date '+%F %T')] $*" >> "$LOG"; }
TSOF=AAGCAGTGGTATCAACGCAGAGTACATGGG; TSOR=CCCATGTACTCTGCGTTGATACCACTGCTT
TSOF25=AAGCAGTGGTATCAACGCAGAGTAC; P25R=GTACTCTGCGTTGATACCACTGCTT
LIBS="20220010_S2 20220011_S3 20220012_S4 NC_S96 S20260175-T_S1 S20260176-F_S2 S20260277-N_S1 S20260283-T_S7 S20260289-C_S13 S20260313-T_S37 S20260307-N_S31 S20260308-N_S32 S20260321-N_S45"
mkdir -p "$W/x10" "$W/logs" "$W/out"
run_one(){
  local S=$1 O=$2
  local F1=$REF/in/${S}_fp_R1.fastq.gz F2=$REF/in/${S}_fp_R2.fastq.gz
  local O1=$W/x10/${S}_O${O}_R1.fastq.gz O2=$W/x10/${S}_O${O}_R2.fastq.gz
  [ -s "$O1" ] && return 0
  local t0=$(date +%s)
  cutadapt -j 4 -O "$O" -e 0.1 -n 3 --quiet \
    -g X$TSOF -g X$TSOR -g X$TSOF25 -G X$TSOF -G X$TSOR -G X$TSOF25 \
    -a ${TSOR}X -a ${TSOF}X -a ${P25R}X -A ${TSOR}X -A ${TSOF}X -A ${P25R}X \
    -o "$O1" -p "$O2" "$F1" "$F2" >> "$LOG" 2>&1
  local rc=$?; local t1=$(date +%s)
  echo -e "x10_sweep\t$S\t$O\t$((t1-t0))\t$rc" >> "$T"
  log "x10_sweep $S O=$O rc=$rc sec=$((t1-t0))"
}
export -f run_one; export W REF LOG T TSOF TSOR TSOF25 P25R
for S in $LIBS; do for O in 5 6 7 8 9 10 11 12 13; do echo "$S $O"; done; done \
  | xargs -P 4 -n 2 bash -c 'run_one "$@"' _
echo SWEEP_DONE >> "$LOG"
