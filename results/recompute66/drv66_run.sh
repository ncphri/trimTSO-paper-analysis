#!/bin/bash
# drv66_run.sh — ext66 実走: fastp（ext20/51/68 同一 recipe verbatim）＋ trim 再走（trimTSO・x10・none=fp）
#   入力 = work/ext66/in/<S>_R{1,2}.pub.fastq.gz（＝ ext65 除去後データのコピー）
#   書き込み = work/ext66/ のみ
set -u
W=work/ext66
LOG=$W/logs/run.log
T=$W/times_run.tsv
[ -s $T ] || printf 'sample\tstep\tsec\trc\n' > $T
log(){ echo "[$(date '+%F %T')] $*" >> $LOG; }
run(){ local tag=$1 s=$2; shift 2; local t0=$(date +%s); "$@" >> $LOG 2>&1; local rc=$?; local t1=$(date +%s)
       echo -e "$s\t$tag\t$((t1-t0))\t$rc" >> $T
       log "$tag $s rc=$rc sec=$((t1-t0))"
       if [ $rc -ne 0 ]; then log "STEP_FAILED $tag $s"; return 1; fi; return 0; }

ADAP=$W/fa/PaFuM2_adapters_noTSO.fa
PB=$W/bin/trimTSO
FAH2=$W/fa/TSO2H2.fa
X10=$W/scripts/x10.sh

LIBS="20220010_S2 20220011_S3 20220012_S4 NC_S96 S20260175-T_S1 S20260176-F_S2 S20260277-N_S1 S20260283-T_S7 S20260289-C_S13 S20260299-U_S23 S20260307-N_S31 S20260308-N_S32 S20260313-T_S37 S20260318-T_S42 S20260320-T_S44 S20260321-N_S45"

for S in $LIBS; do
  R1=$W/in/${S}_R1.pub.fastq.gz; R2=$W/in/${S}_R2.pub.fastq.gz
  F1=$W/fp_in/${S}_fp_R1.fastq.gz; F2=$W/fp_in/${S}_fp_R2.fastq.gz
  # ── fastp（本番 recipe verbatim）──
  if [ ! -s $F1 ]; then
    run fastp $S /usr/local/bin/fastp -i $R1 -I $R2 \
      -o $F1 -O $F2 --thread 6 --low_complexity_filter --adapter_fasta $ADAP \
      -5 -3 -M 30 -q 30 -u 25 --length_required 50 --trim_poly_g \
      -h $W/fp_in/${S}_fastp.html -j $W/fp_in/${S}_fastp.json || exit 1
  else log "FASTP_SKIP $S"; fi
  # ── trim trimTSO ──
  for ARM in trimTSO; do
    case $ARM in trimTSO) BIN=$PB FA=$FAH2;; esac
    O1=$W/out/${S}_${ARM}_R1.fastq.gz; O2=$W/out/${S}_${ARM}_R2.fastq.gz
    if [ ! -s $O1 ]; then
      D=$W/work/${ARM}_$S; mkdir -p $D
      run trim$ARM $S $BIN -i $F1 -I $F2 -o $D/arm.t1 -O $D/arm.t2 -s $D/arm.ts -f $FA -l 0 -r -p -t 4 || exit 1
      gzip -f $D/arm.t1.fastq $D/arm.t2.fastq $D/arm.ts.fastq
      mv -f $D/arm.t1.fastq.gz $O1; mv -f $D/arm.t2.fastq.gz $O2; mv -f $D/arm.ts.fastq.gz $W/out/${S}_${ARM}_ts.fastq.gz
      rm -rf $D
    else log "TRIM_${ARM}_SKIP $S"; fi
  done
  # ── x10（cutadapt 本番 -O 13）──
  O1=$W/out/${S}_x10_R1.fastq.gz; O2=$W/out/${S}_x10_R2.fastq.gz
  if [ ! -s $O1 ]; then
    run trim_x10 $S bash $X10 $F1 $F2 $O1 $O2 || exit 1
  else log "TRIM_x10_SKIP $S"; fi
  log "LIB_DONE $S"
done
# 2段処理 段2（-O 8・5'のみ）＝ 元10（16,378 再計算用）
TSOF=AAGCAGTGGTATCAACGCAGAGTACATGGG; TSOR=CCCATGTACTCTGCGTTGATACCACTGCTT
TSOF25=AAGCAGTGGTATCAACGCAGAGTAC
ORIG="20220010_S2 20220011_S3 20220012_S4 NC_S96 S20260175-T_S1 S20260176-F_S2 S20260277-N_S1 S20260283-T_S7 S20260289-C_S13 S20260313-T_S37"
for S in $ORIG; do
  T1=$W/ts8/${S}_R1.fastq.gz; T2=$W/ts8/${S}_R2.fastq.gz
  if [ ! -s $T1 ]; then
    t0=$(date +%s)
    cutadapt -j 4 -O 8 -e 0.1 -n 3 --quiet \
      -g X$TSOF -g X$TSOR -g X$TSOF25 -G X$TSOF -G X$TSOR -G X$TSOF25 \
      --quiet -o $T1 -p $T2 $W/out/${S}_x10_R1.fastq.gz $W/out/${S}_x10_R2.fastq.gz >> $LOG 2>&1
    rc=$?; t1=$(date +%s); echo -e "$S\tstage2_O8\t$((t1-t0))\t$rc" >> $T
    log "stage2_O8 $S rc=$rc sec=$((t1-t0))"
    [ $rc -ne 0 ] && { log "STEP_FAILED stage2 $S"; exit 1; }
  else log "STAGE2_SKIP $S"; fi
done
md5sum $W/fp_in/*_fp_R*.fastq.gz $W/out/*.fastq.gz $W/ts8/*.fastq.gz > $W/out_md5.txt 2>/dev/null
log RUN66_DONE
echo RUN66_DONE
