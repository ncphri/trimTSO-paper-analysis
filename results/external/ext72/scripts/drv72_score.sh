#!/bin/bash
# drv72_score.sh — ext72: 3 指標（exact13 / window-residual(=verbatim res13) / short(10-12bp)）分解採点
# 入力 = ext70/71 既存 trim 出力のみ（再走なし）。窓ロジック = run_eb1129(_paper) verbatim + res 窓長分解のみ。
# 単端サンプル（RVA*）は R2=R1（drv70/71 と同一適応）。sub1m サンプルは 70/71 ctrlsub と同一ファイル。
set -u
W70=work/ext70; W71=work/ext71; W=work/ext72
LOG=$W/logs/score72.log
T=$W/times72.tsv; [ -s $T ] || printf 'tag\tsample\tsec\trc\n' > $T
log(){ echo "[$(date '+%F %T')] $*" >> $LOG; }
run_eb(){ local tag=$1 s=$2 SC=$3 OUT=$4; shift 4
  local t0=$(date +%s)
  python3 $W/scripts/$SC "$s" "$@" > $OUT 2>>$LOG; local rc=$?
  local t1=$(date +%s)
  echo -e "$tag\t$s\t$((t1-t0))\t$rc" >> $T; log "$tag $s $SC rc=$rc sec=$((t1-t0))"; return $rc; }
score_unit(){ local s=$1; shift
  run_eb dec_our "$s" run_eb1129_dec.py $W/score/dec_our_${s}.tsv "$@"
  run_eb dec_RLB "$s" run_eb1129_paper_dec.py $W/score/dec_RLB_${s}.tsv "$@"
}
# 入力リスト生成（採点単位ごと）
list_full(){ local S=$1 L
  L="none:$W70/fp_in/${S}_fp_R1.fastq.gz:$W70/fp_in/${S}_fp_R2.fastq.gz"
  case $S in EXT_RVA*) L="none:$W70/fp_in/${S}_fp_R1.fastq.gz:$W70/fp_in/${S}_fp_R1.fastq.gz";; esac
  for A in trimTSO trimTSO_RLB trimTSO_NEB redacted x10 x11; do
    local R1=$W70/out/${S}_${A}_R1.fastq.gz; [ -s $R1 ] || continue
    local R2=$W70/out/${S}_${A}_R2.fastq.gz
    case $S in EXT_RVA*) R2=$R1;; esac
    [ -s $R2 ] && L="$L $A:$R1:$R2"
  done
  for A in x10_RLB x11_RLB; do
    local R1=$W71/out/${S}_${A}_R1.fastq.gz; [ -s $R1 ] || continue
    local R2=$W71/out/${S}_${A}_R2.fastq.gz
    case $S in EXT_RVA*) R2=$R1;; esac
    [ -s $R2 ] && L="$L $A:$R1:$R2"
  done
  echo $L; }
list_sub1m(){ local S=$1 L=""
  for A in none trimTSO trimTSO_RLB trimTSO_NEB x10; do
    local R1=$W70/ctrlsub/${S}_${A}_sub1m_R1.fastq.gz R2=$W70/ctrlsub/${S}_${A}_sub1m_R2.fastq.gz
    [ -s $R1 ] && [ -s $R2 ] && L="$L $A:$R1:$R2"
  done
  for A in redacted x11 x10_RLB x11_RLB; do
    local R1=$W71/ctrlsub/${S}_${A}_sub1m_R1.fastq.gz R2=$W71/ctrlsub/${S}_${A}_sub1m_R2.fastq.gz
    [ -s $R1 ] && [ -s $R2 ] && L="$L $A:$R1:$R2"
  done
  echo $L; }
list_intern(){ local S=$1 L D=$W70/intern/out D29=/home/ngsuser/Documents/261029Fastq
  L="none:$D29/${S}_L001_R1_001.fastq.gz:$D29/${S}_L001_R2_001.fastq.gz"
  for A in trimTSO trimTSO_RLB; do
    [ -s $D/${S}_${A}_R1.fastq.gz ] && L="$L $A:$D/${S}_${A}_R1.fastq.gz:$D/${S}_${A}_R2.fastq.gz"
  done
  echo $L; }
list_neg(){ local S=$1 D=/home/ngsuser/Documents/230327Fastq
  echo "none:$D/${S}_L001_R1_001.fastq.gz:$D/${S}_L001_R2_001.fastq.gz"; }

if [ "${1:-}" = "--list" ]; then
  for S in EXT_HCM31 EXT_RVA100s EXT_RVA13s; do list_full $S | tr ' ' '\n'; done
  for S in EXT_HCM107 EXT_HCM11 CTRL_100sI CTRL_13sI; do list_sub1m $S | tr ' ' '\n'; done
  for S in S20260277-N_S1 S20260283-T_S7; do list_intern $S | tr ' ' '\n'; done
  for S in 20220010_S2 20220011_S3 20220012_S4; do list_neg $S | tr ' ' '\n'; done
  exit 0
fi

for S in EXT_HCM31 EXT_RVA100s EXT_RVA13s; do
  ( score_unit $S $(list_full $S) ) &
done
for S in EXT_HCM107 EXT_HCM11 CTRL_100sI CTRL_13sI; do
  ( score_unit ${S}_sub1m $(list_sub1m $S) ) &
done
for S in S20260277-N_S1 S20260283-T_S7; do
  ( score_unit INT_$S $(list_intern $S) ) &
done
for S in 20220010_S2 20220011_S3 20220012_S4; do
  ( score_unit NEG23_$S $(list_neg $S) ) &
done
wait
log ALL_UNITS_DONE
echo SCORE72_DONE >> $LOG
