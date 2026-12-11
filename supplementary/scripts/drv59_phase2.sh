#!/bin/bash
# drv59_phase2.sh — ext59 Phase2: 分類再現（posclass59）＋ 独立基準①（kmerscan59）＋ 独立基準②（loose59）
#   ＋ cutadapt 緩い誤差（別エンジン対照）。書き込み = work/ext59/ のみ。
set -u
W=work/ext59
LOG=$W/logs/phase2.log
T=$W/times_phase2.tsv
[ -s "$T" ] || printf 'step\tsample\tsec\trc\n' > $T
log(){ echo "[$(date '+%F %T')] $*" >> $LOG; }
timed(){ local tag=$1 s=$2; shift 2; local t0=$(date +%s); "$@" >> $LOG 2>&1; local rc=$?; local t1=$(date +%s)
  echo -e "$tag\t$s\t$((t1-t0))\t$rc" >> $T; log "$tag $s rc=$rc sec=$((t1-t0))"; [ $rc -ne 0 ] && return 1; return 0; }
LIBS="20220010_S2 20220011_S3 20220012_S4 NC_S96 S20260175-T_S1 S20260176-F_S2 S20260277-N_S1 S20260283-T_S7 S20260289-C_S13 S20260313-T_S37 S20260307-N_S31 S20260308-N_S32 S20260321-N_S45 S20260320-T_S44 S20260318-T_S42 S20260299-U_S23"
mkdir -p $W/out $W/names
# ── 1. posclass59（none＝fp入力 / trimTSO）──
for S in $LIBS; do
  timed posclass_none $S python3 $W/scripts/posclass59.py $S none $W/in/${S}_fp_R1.fastq.gz $W/in/${S}_fp_R2.fastq.gz $W/out/posclass59.tsv || continue
  timed posclass_P $S python3 $W/scripts/posclass59.py $S trimTSO $W/out_real/${S}_trimTSO_R1.fastq.gz $W/out_real/${S}_trimTSO_R2.fastq.gz $W/out/posclass59.tsv || continue
done
# ── 2. 独立基準① k4〜k8 末端一致率（none vs trimTSO）──
for S in $LIBS; do
  timed kmer_none $S python3 $W/scripts/kmerscan59.py none_$S $W/out/kmer59.tsv R1=$W/in/${S}_fp_R1.fastq.gz R2=$W/in/${S}_fp_R2.fastq.gz || continue
  timed kmer_P $S python3 $W/scripts/kmerscan59.py P_$S $W/out/kmer59.tsv R1=$W/out_real/${S}_trimTSO_R1.fastq.gz R2=$W/out_real/${S}_trimTSO_R2.fastq.gz || continue
done
# ── 3. 独立基準② 緩い誤差（13bp窓・≤2mm・両端）（none vs trimTSO vs trimTSO 除去断片 ts）──
for S in $LIBS; do
  timed loose_none $S python3 $W/scripts/loose59.py none_$S $W/out/loose59.tsv R1=$W/in/${S}_fp_R1.fastq.gz R2=$W/in/${S}_fp_R2.fastq.gz || continue
  timed loose_P $S python3 $W/scripts/loose59.py P_$S $W/out/loose59.tsv names=$W/names/looseP_${S}.tsv R1=$W/out_real/${S}_trimTSO_R1.fastq.gz R2=$W/out_real/${S}_trimTSO_R2.fastq.gz || continue
  timed loose_ts $S python3 $W/scripts/loose59.py ts_$S $W/out/loose59.tsv R1=$W/out_real/${S}_trimTSO_ts.fastq.gz R2=/dev/null || continue
done
# ── 4. cutadapt 緩い誤差（別エンジン・-O 8 -N 2、3 ライブラリー none vs trimTSO）──
TSOF=AAGCAGTGGTATCAACGCAGAGTACATGGG; TSOR=CCCATGTACTCTGCGTTGATACCACTGCTT
PRF=AAGCAGTGGTATCAACGCAGAGTAC; PRR=GTACTCTGCGTTGATACCACTGCTT
for S in 20220010_S2 S20260283-T_S7 S20260320-T_S44; do
  for ARM in none trimTSO; do
    if [ $ARM = none ]; then A1=$W/in/${S}_fp_R1.fastq.gz; A2=$W/in/${S}_fp_R2.fastq.gz; else A1=$W/out_real/${S}_trimTSO_R1.fastq.gz; A2=$W/out_real/${S}_trimTSO_R2.fastq.gz; fi
    t0=$(date +%s)
    cutadapt -j 4 -O 8 -N 2 -n 3 --quiet \
      -g X$TSOF -g X$TSOR -g X$PRF -g X$PRR -G X$TSOF -G X$TSOR -G X$PRF -G X$PRR \
      -a ${TSOR}X -a ${TSOF}X -a ${PRR}X -A ${TSOR}X -A ${TSOF}X -A ${PRR}X \
      -o /dev/null -p /dev/null $A1 $A2 > $W/out/cutloose_${S}_${ARM}.txt 2>&1
    rc=$?; t1=$(date +%s); echo -e "cutloose\t$S-$ARM\t$((t1-t0))\t$rc" >> $T; log "cutloose $S $ARM rc=$rc"
  done
done
echo PHASE2_DONE >> $LOG
