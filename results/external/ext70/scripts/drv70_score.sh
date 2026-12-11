#!/bin/bash
# drv70_score.sh — サンプル別採点: 全 arm に対して
#   A) run_eb1129 verbatim（我々 TSOF/TSOR 窓）
#   B) run_eb1129_paper（RLB 窓）
#   C) run_eb1129_paperNEB（NEB SSP 窓・HCM31/CTRL_100sI のみ＝配列別比較の対照）
#   D) posclass62 verbatim / E) posclass_paper（RLB）→ 代表サンプル
# 単端サンプル（RVA*）は R2=R1 を渡す（単端適応・正直記録）
set -u
W=work/ext70
LOG=$W/logs/score70.log
mkdir -p $W/score $W/out/posclass
log(){ echo "[$(date '+%F %T')] $*" >> $LOG; }
: > $W/score/arms_present.tsv

# arm 完了待ち（base + paper）
while true; do
  a=$(grep -c BASE_ARMS_DONE $W/logs/run70.log 2>/dev/null || true)
  b=$(grep -c PAPER_ARMS_DONE $W/logs/run70.log 2>/dev/null || true)
  [ "$a" -ge 1 ] && [ "$b" -ge 1 ] && break
  sleep 30
done
log ARMS_WAIT_DONE

# 完了待ち中に base 再走（trimTSO/redacted 失敗分）分の整合: out/ に arm 出力の存在確認
# 存在する arm だけで採点表を作る
pair_arms(){ local S=$1; local list=""
  for A in none trimTSO trimTSO_RLB trimTSO_NEB x10 x11; do
    if [ $A = none ]; then
      [ -s $W/fp_in/${S}_fp_R1.fastq.gz ] && list="$list none:$W/fp_in/${S}_fp_R1.fastq.gz:$W/fp_in/${S}_fp_R2.fastq.gz"
    else
      [ -s $W/out/${S}_${A}_R1.fastq.gz ] && [ -s $W/out/${S}_${A}_R2.fastq.gz ] && list="$list $A:$W/out/${S}_${A}_R1.fastq.gz:$W/out/${S}_${A}_R2.fastq.gz"
    fi
  done
  echo $list; }
single_arms(){ local S=$1; local list=""
  for A in none trimTSO trimTSO_RLB trimTSO_NEB x10 x11; do
    if [ $A = none ]; then
      [ -s $W/fp_in/${S}_fp_R1.fastq.gz ] && list="$list none:$W/fp_in/${S}_fp_R1.fastq.gz:$W/fp_in/${S}_fp_R1.fastq.gz"
    else
      [ -s $W/out/${S}_${A}_R1.fastq.gz ] && list="$list $A:$W/out/${S}_${A}_R1.fastq.gz:$W/out/${S}_${A}_R1.fastq.gz"
    fi
  done
  echo $list; }

run_eb(){ local S=$1 SC=$2 OUT=$3; shift 3
  python3 $W/scripts/$SC "$S" "$@" > $OUT 2>>$LOG; log "EB $S $SC rc=$?"; }
run_pc(){ local S=$1 A=$2 SC=$3 R1=$4 R2=$5
  local tag
  case $SC in posclass62.py) tag=our;; posclass_paper.py) tag=RLB;; *) tag=NEB;; esac
  local out=$W/out/posclass/pc70_${S}_${A}_${tag}.tsv
  [ -s $out ] && return 0
  python3 $W/scripts/$SC "$S" "$A" "$R1" "$R2" "$out" >> $LOG 2>&1; log "PC $S $A $SC rc=$?"; }

# ── ペア サンプル ──
for S in EXT_HCM31 EXT_HCM107 EXT_HCM11 CTRL_100sI CTRL_13sI; do
  L=$(pair_arms $S)
  run_eb $S run_eb1129.py $W/score/eb1129_our_${S}.tsv $L &
  run_eb $S run_eb1129_paper.py $W/score/eb1129_RLB_${S}.tsv $L &
  case $S in EXT_HCM31|CTRL_100sI) run_eb $S run_eb1129_paperNEB.py $W/score/eb1129_NEB_${S}.tsv $L &;; esac
done
# ── 単端サンプル（ONT・R2=R1 適応）──
for S in EXT_RVA100s EXT_RVA13s; do
  L=$(single_arms $S)
  run_eb $S run_eb1129.py $W/score/eb1129_our_${S}.tsv $L &
  run_eb $S run_eb1129_paper.py $W/score/eb1129_RLB_${S}.tsv $L &
  case $S in EXT_RVA100s) run_eb $S run_eb1129_paperNEB.py $W/score/eb1129_NEB_${S}.tsv $L &;; esac
done
wait
log EB_ALL_DONE
# posclass（代表: HCM31 全 arm / RVA100s 全 arm / CTRL_100sI none+trimTSO+trimTSO_RLB+x10）
for A in none trimTSO trimTSO_RLB trimTSO_NEB x10 x11; do
  R1=$W/out/EXT_HCM31_${A}_R1.fastq.gz; R2=$W/out/EXT_HCM31_${A}_R2.fastq.gz
  [ $A = none ] && { R1=$W/fp_in/EXT_HCM31_fp_R1.fastq.gz; R2=$W/fp_in/EXT_HCM31_fp_R2.fastq.gz; }
  [ -s $R1 ] || continue
  run_pc EXT_HCM31 $A posclass62.py $R1 $R2 &
  run_pc EXT_HCM31 $A posclass_paper.py $R1 $R2 &
  [ $A = trimTSO_NEB ] && run_pc EXT_HCM31 $A posclass_paperNEB.py $R1 $R2 &
done
for A in none trimTSO trimTSO_RLB trimTSO_NEB x10 x11; do
  R1=$W/out/EXT_RVA100s_${A}_R1.fastq.gz
  [ $A = none ] && R1=$W/fp_in/EXT_RVA100s_fp_R1.fastq.gz
  [ -s $R1 ] || continue
  run_pc EXT_RVA100s $A posclass62.py $R1 $R1 &
  run_pc EXT_RVA100s $A posclass_paper.py $R1 $R1 &
done
for A in none trimTSO trimTSO_RLB x10; do
  R1=$W/out/CTRL_100sI_${A}_R1.fastq.gz; R2=$W/out/CTRL_100sI_${A}_R2.fastq.gz
  [ $A = none ] && { R1=$W/fp_in/CTRL_100sI_fp_R1.fastq.gz; R2=$W/fp_in/CTRL_100sI_fp_R2.fastq.gz; }
  [ -s $R1 ] || continue
  run_pc CTRL_100sI $A posclass62.py $R1 $R2 &
  run_pc CTRL_100sI $A posclass_paper.py $R1 $R2 &
done
wait
log PC_ALL_DONE
echo SCORE70_DONE >> $LOG
