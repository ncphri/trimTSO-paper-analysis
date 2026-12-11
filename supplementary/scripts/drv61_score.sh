#!/bin/bash
# drv61_score.sh — ext61 Phase2: 3 軸採点
#   軸①② = run_eb1129.py verbatim（res13%・k4〜k12 末端短残り hist・zero/lost）
#   軸③   = score61.py（クリーンリード誤切断率・入力 fp と出力の同名リード配列比較）
#   書き込み = work/ext61/ のみ
set -u
W=work/ext61
REF=work/ext59
LOG=$W/logs/score.log
T=$W/times_score.tsv
[ -s "$T" ] || printf 'step\tsample\tsec\trc\n' > "$T"
log(){ echo "[$(date '+%F %T')] $*" >> "$LOG"; }
LIBS="20220010_S2 20220011_S3 20220012_S4 NC_S96 S20260175-T_S1 S20260176-F_S2 S20260277-N_S1 S20260283-T_S7 S20260289-C_S13 S20260313-T_S37 S20260307-N_S31 S20260308-N_S32 S20260321-N_S45"
mkdir -p "$W/score" "$W/out"
score_lib(){
  local S=$1
  local ARGS=(none:$REF/in/${S}_fp_R1.fastq.gz:$REF/in/${S}_fp_R2.fastq.gz)
  for O in 5 6 7 8 9 10 11 12 13; do
    ARGS+=("O${O}:$W/x10/${S}_O${O}_R1.fastq.gz:$W/x10/${S}_O${O}_R2.fastq.gz")
  done
  ARGS+=("trimTSO:$REF/out_real/${S}_trimTSO_R1.fastq.gz:$REF/out_real/${S}_trimTSO_R2.fastq.gz")
  local t0=$(date +%s)
  python3 $W/scripts/run_eb1129.py "$S" "${ARGS[@]}" > "$W/score/score_${S}.tsv" 2>>"$LOG"
  local rc=$?; local t1=$(date +%s)
  echo -e "eb1129\t$S\t$((t1-t0))\t$rc" >> "$T"; log "eb1129 $S rc=$rc sec=$((t1-t0))"
}
mis_lib(){
  local S=$1 O=$2   # O = 5..13 or trimTSO
  local t0=$(date +%s) rc=0
  if [ "$O" = trimTSO ]; then
    python3 $W/scripts/score61.py "$S:trimTSO" "$W/out/misedit61.tsv" \
      $REF/in/${S}_fp_R1.fastq.gz $REF/in/${S}_fp_R2.fastq.gz \
      $REF/out_real/${S}_trimTSO_R1.fastq.gz $REF/out_real/${S}_trimTSO_R2.fastq.gz >> "$LOG" 2>&1 || rc=$?
  else
    python3 $W/scripts/score61.py "$S:O${O}" "$W/out/misedit61.tsv" \
      $REF/in/${S}_fp_R1.fastq.gz $REF/in/${S}_fp_R2.fastq.gz \
      $W/x10/${S}_O${O}_R1.fastq.gz $W/x10/${S}_O${O}_R2.fastq.gz >> "$LOG" 2>&1 || rc=$?
  fi
  local t1=$(date +%s)
  echo -e "misedit\t$S-O${O}\t$((t1-t0))\t$rc" >> "$T"; log "misedit $S O=$O rc=$rc"
}
export -f score_lib mis_lib; export W REF LOG T
# Phase2a: run_eb1129（13 ライブラリー並列）
echo "$LIBS" | tr ' ' '\n' | xargs -P 13 -n 1 bash -c 'score_lib "$@"' _
# Phase2b: 誤切断（13×10 並列 12）
{ for S in $LIBS; do for O in 5 6 7 8 9 10 11 12 13 trimTSO; do echo "$S $O"; done; done; } \
  | xargs -P 12 -n 2 bash -c 'mis_lib "$@"' _
cat "$W"/score/score_*.tsv > "$W/out/score_eb1129_all.tsv"
echo SCORE_DONE >> "$LOG"
