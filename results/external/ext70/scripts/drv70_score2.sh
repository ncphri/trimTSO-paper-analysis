#!/bin/bash
# drv70_score2.sh — サンプル別: 全 arm 出力が揃い次第そのサンプルを採点（全局待ちしない）
set -u
W=work/ext70
LOG=$W/logs/score70.log
mkdir -p $W/score $W/out/posclass
log(){ echo "[$(date '+%F %T')] $*" >> $LOG; }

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
sample_ready(){ local S=$1
  local need="trimTSO trimTSO_RLB x10 x11"
  case $S in EXT_HCM31|EXT_RVA100s) need="$need trimTSO_NEB";; esac
  case $S in CTRL_100sI) need="$need";; esac
  for A in $need; do
    case $S in EXT_RVA100s|EXT_RVA13s)
      [ -s $W/out/${S}_${A}_R1.fastq.gz ] || return 1;;
    *)
      [ -s $W/out/${S}_${A}_R1.fastq.gz ] && [ -s $W/out/${S}_${A}_R2.fastq.gz ] || return 1;;
    esac
  done
  return 0; }

run_eb(){ local S=$1 SC=$2 OUT=$3; shift 3
  python3 $W/scripts/$SC "$S" "$@" > $OUT 2>>$LOG; log "EB $S $SC rc=$?"; }
run_pc(){ local S=$1 A=$2 SC=$3 R1=$4 R2=$5
  local tag
  case $SC in posclass62.py) tag=our;; posclass_paper.py) tag=RLB;; *) tag=NEB;; esac
  local out=$W/out/posclass/pc70_${S}_${A}_${tag}.tsv
  [ -s $out ] && return 0
  python3 $W/scripts/$SC "$S" "$A" "$R1" "$R2" "$out" >> $LOG 2>&1; log "PC $S $A $SC rc=$?"; }
score_sample(){ local S=$1
  local L
      case $S in EXT_RVA100s|EXT_RVA13s) L=$(single_arms $S);; *) L=$(pair_arms $S);; esac
  run_eb $S run_eb1129.py $W/score/eb1129_our_${S}.tsv $L
  run_eb $S run_eb1129_paper.py $W/score/eb1129_RLB_${S}.tsv $L
  case $S in EXT_HCM31|EXT_RVA100s|CTRL_100sI) run_eb $S run_eb1129_paperNEB.py $W/score/eb1129_NEB_${S}.tsv $L;; esac
  # posclass（代表 arm）
  for A in none trimTSO trimTSO_RLB x10; do
    case $S in EXT_RVA100s|EXT_RVA13s)
      local R1=$W/out/${S}_${A}_R1.fastq.gz
      local R2=$R1
      [ $A = none ] && { R1=$W/fp_in/${S}_fp_R1.fastq.gz; R2=$R1; }
      [ -s $R1 ] || continue
      run_pc $S $A posclass62.py $R1 $R2 &
      run_pc $S $A posclass_paper.py $R1 $R2 &
      ;;
    *)
      local R1=$W/out/${S}_${A}_R1.fastq.gz
      local R2=$W/out/${S}_${A}_R2.fastq.gz
      [ $A = none ] && { R1=$W/fp_in/${S}_fp_R1.fastq.gz; R2=$W/fp_in/${S}_fp_R2.fastq.gz; }
      [ -s $R1 ] || continue
      run_pc $S $A posclass62.py $R1 $R2 &
      run_pc $S $A posclass_paper.py $R1 $R2 &
      ;;
    esac
  done
  if [ $S = EXT_HCM31 ]; then
    run_pc $S trimTSO_NEB posclass_paperNEB.py $W/out/EXT_HCM31_trimTSO_NEB_R1.fastq.gz $W/out/EXT_HCM31_trimTSO_NEB_R2.fastq.gz
  fi
  wait
  log "SAMPLE_SCORED $S"
}

ALL="EXT_RVA13s EXT_RVA100s CTRL_100sI CTRL_13sI EXT_HCM31 EXT_HCM11 EXT_HCM107"
done_list=""
while true; do
  all_done=1
  for S in $ALL; do
    case " $done_list " in *" $S "*) continue;; esac
    all_done=0
    if sample_ready $S && ! pgrep -f "trimTSO_[PE] .*(/|)${S}_fp_R1" >/dev/null 2>&1; then
      score_sample $S && done_list="$done_list $S"
    fi
  done
  [ $all_done -eq 1 ] && break
  sleep 60
done
log SCORE2_ALL_DONE
echo SCORE70_DONE >> $LOG
