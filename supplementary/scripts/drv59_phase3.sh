#!/bin/bash
# drv59_phase3.sh — ext59 Phase3: 元10 で x10 2段処理（段1=本番 recipe・段2=5'のみ -O 8）再走
#   → 16,378 本（at_5p 残存）再導出 → trimTSO 出力の同名リードへ独立基準②（13bp≤2mm）＋ exact 分類を適用
# 書き込み = work/ext59/ のみ
set -u
W=work/ext59
LOG=$W/logs/phase3.log
T=$W/times_phase3.tsv
[ -s "$T" ] || printf 'step\tsample\tsec\trc\n' > $T
log(){ echo "[$(date '+%F %T')] $*" >> $LOG; }
TSOF=AAGCAGTGGTATCAACGCAGAGTACATGGG; TSOR=CCCATGTACTCTGCGTTGATACCACTGCTT
TSOF25=AAGCAGTGGTATCAACGCAGAGTAC; P25R=GTACTCTGCGTTGATACCACTGCTT
ORIG="20220010_S2 20220011_S3 20220012_S4 NC_S96 S20260175-T_S1 S20260176-F_S2 S20260277-N_S1 S20260283-T_S7 S20260289-C_S13 S20260313-T_S37"
mkdir -p $W/x10 $W/out
for S in $ORIG; do
  F1=$W/in/${S}_fp_R1.fastq.gz; F2=$W/in/${S}_fp_R2.fastq.gz
  S1a=$W/x10/${S}_s1_R1.fastq.gz; S1b=$W/x10/${S}_s1_R2.fastq.gz
  if [ ! -s $S1a ]; then
    t0=$(date +%s)
    cutadapt -j 4 -O 13 -e 0.1 -n 3 --quiet \
      -g X$TSOF -g X$TSOR -g X$TSOF25 -G X$TSOF -G X$TSOR -G X$TSOF25 \
      -a ${TSOR}X -a ${TSOF}X -a ${P25R}X -A ${TSOR}X -A ${TSOF}X -A ${P25R}X \
      -o $S1a -p $S1b $F1 $F2 >> $LOG 2>&1
    rc=$?; t1=$(date +%s); echo -e "x10_s1\t$S\t$((t1-t0))\t$rc" >> $T; log "x10_s1 $S rc=$rc"
    [ $rc -ne 0 ] && continue
  fi
  S2a=$W/x10/${S}_s2_R1.fastq.gz; S2b=$W/x10/${S}_s2_R2.fastq.gz
  if [ ! -s $S2a ]; then
    t0=$(date +%s)
    cutadapt -j 4 -O 8 -e 0.1 -n 3 --quiet \
      -g X$TSOF -g X$TSOR -g X$TSOF25 -G X$TSOF -G X$TSOR -G X$TSOF25 \
      -o $S2a -p $S2b $S1a $S1b >> $LOG 2>&1
    rc=$?; t1=$(date +%s); echo -e "x10_s2\t$S\t$((t1-t0))\t$rc" >> $T; log "x10_s2 $S rc=$rc"
    [ $rc -ne 0 ] && continue
  fi
  # at_5p 残存名抽出（段2出力・mate 別）
  rm -f $W/out/resid_${S}_R1.txt $W/out/resid_${S}_R2.txt
  python3 $W/scripts/resid59.py extract $S2a $W/out/resid_${S}_R1.txt >> $LOG 2>&1; echo "extract_R1 $S rc=$?" >> $LOG
  python3 $W/scripts/resid59.py extract $S2b $W/out/resid_${S}_R2.txt >> $LOG 2>&1; echo "extract_R2 $S rc=$?" >> $LOG
  # trimTSO 出力同名リード照合（②緩い誤差＋ exact 分類）
  python3 $W/scripts/resid59.py check $W/out_real/${S}_trimTSO_R1.fastq.gz $W/out/resid_${S}_R1.txt $W/out/residloose59_P.tsv >> $LOG 2>&1; echo "check_R1 $S rc=$?" >> $LOG
  python3 $W/scripts/resid59.py check $W/out_real/${S}_trimTSO_R2.fastq.gz $W/out/resid_${S}_R2.txt $W/out/residloose59_P.tsv >> $LOG 2>&1; echo "check_R2 $S rc=$?" >> $LOG
done
# 段2出力自体の positive control（at_5p 検出が効くこと）は extract 行数で確認可能
echo PHASE3_DONE >> $LOG
