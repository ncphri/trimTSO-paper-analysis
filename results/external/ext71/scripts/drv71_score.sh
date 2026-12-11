#!/bin/bash
# drv71_score.sh — ext71 採点（scorer は ext70 の verbatim 引用・書込みは work/ext71 のみ）
#  A) 全量サンプル EXT_HCM31/EXT_RVA100s/EXT_RVA13s: 新 arm x10_RLB/x11_RLB を両窓採点
#  B) sub1m サンプル EXT_HCM107/EXT_HCM11/CTRL_100sI/CTRL_13sI:
#     redacted/x11/x10_RLB/x11_RLB の sub1m（head -4000000 行＝100万ペア・ctrlsub70.sh と同一手順）を
#     71/ctrlsub に作成 → 4 arm を両窓採点（none/trimTSO/trimTSO_RLB/x10 は 70 の既存 sub1m 採点表を併記）
#  C) posclass（RLB 窓・posclass_paper.py verbatim）: EXT_HCM31（ペア）/ EXT_RVA100s（単端・R2=R1）の
#     x10_RLB/x11_RLB（全量 arm 出力）
# 単端サンプルは R2=R1 を渡す（drv70_score.sh と同一適応・正直記録）
set -u
SRC=work/ext70
W=work/ext71
LOG=$W/logs/score71.log
T=$W/times_run71.tsv
[ -s $T ] || printf 'step\tsample\tsec\trc\n' > $T
log(){ echo "[$(date '+%F %T')] $*" >> $LOG; }
timed(){ local tag=$1 s=$2; shift 2; local t0=$(date +%s); "$@" >> $LOG 2>&1; local rc=$?; local t1=$(date +%s)
  echo -e "$tag\t$s\t$((t1-t0))\t$rc" >> $T; log "$tag $s rc=$rc sec=$((t1-t0))"; [ $rc -ne 0 ] && return 1; return 0; }
# run_eb: stdout は採点 tsv へ（drv70_score.sh の run_eb と同じ形・timed の内部リダイレクト衝突回避）
run_eb(){ local tag=$1 s=$2 SC=$3 OUT=$4; shift 4
  local t0=$(date +%s)
  python3 $SRC/scripts/$SC "$s" "$@" > $OUT 2>>$LOG; local rc=$?
  local t1=$(date +%s)
  echo -e "$tag\t$s\t$((t1-t0))\t$rc" >> $T; log "$tag $s $SC rc=$rc sec=$((t1-t0))"; return $rc; }

# ── A) 全量サンプル（新 arm のみ）──
for S in EXT_HCM31 EXT_RVA100s EXT_RVA13s; do
  (
    L=""
    for A in x10_RLB x11_RLB; do
      R1=$W/out/${S}_${A}_R1.fastq.gz
      case $S in EXT_RVA100s|EXT_RVA13s) R2=$R1;; *) R2=$W/out/${S}_${A}_R2.fastq.gz;; esac
      [ -s $R1 ] && [ -s $R2 ] && L="$L $A:$R1:$R2"
    done
    [ -z "$L" ] && { log "SKIP_NEWARMS $S"; exit 0; }
    # shellcheck disable=SC2086
    run_eb eb_our $S run_eb1129.py $W/score/eb71129_our_${S}_new.tsv $L
    # shellcheck disable=SC2086
    run_eb eb_RLB $S run_eb1129_paper.py $W/score/eb71129_RLB_${S}_new.tsv $L
  ) &
done
wait
log PHASE_A_DONE

# ── B) sub1m サンプル（redacted/x11/x10_RLB/x11_RLB の 4 arm）──
for S in EXT_HCM107 EXT_HCM11 CTRL_100sI CTRL_13sI; do
  (
    L=""
    for A in redacted x11 x10_RLB x11_RLB; do
      case $A in
        redacted|x11) R1=$SRC/out/${S}_${A}_R1.fastq.gz; R2=$SRC/out/${S}_${A}_R2.fastq.gz;;
        *)     R1=$W/out/${S}_${A}_R1.fastq.gz;  R2=$W/out/${S}_${A}_R2.fastq.gz;;
      esac
      [ -s $R1 ] && [ -s $R2 ] || { log "NOARM $S $A"; continue; }
      O1=$W/ctrlsub/${S}_${A}_sub1m_R1.fastq.gz; O2=$W/ctrlsub/${S}_${A}_sub1m_R2.fastq.gz
      [ -s $O1 ] || { zcat $R1 | head -4000000 | gzip > $O1; }
      [ -s $O2 ] || { zcat $R2 | head -4000000 | gzip > $O2; }
      L="$L $A:$O1:$O2"
    done
    [ -z "$L" ] && { log "SKIP_SUB1M $S"; exit 0; }
    # shellcheck disable=SC2086
    run_eb eb_our_sub1m ${S}_sub1m run_eb1129.py $W/score/eb71129_our_${S}_sub1m_new.tsv $L
    # shellcheck disable=SC2086
    run_eb eb_RLB_sub1m ${S}_sub1m run_eb1129_paper.py $W/score/eb71129_RLB_${S}_sub1m_new.tsv $L
  ) &
done
wait
log PHASE_B_DONE

# ── C) posclass（代表サンプル・x10_RLB/x11_RLB・RLB 窓）──
for A in x10_RLB x11_RLB; do
  [ -s $W/out/EXT_HCM31_${A}_R1.fastq.gz ] && \
    timed pc_RLB EXT_HCM31_$A python3 $SRC/scripts/posclass_paper.py EXT_HCM31 $A \
      $W/out/EXT_HCM31_${A}_R1.fastq.gz $W/out/EXT_HCM31_${A}_R2.fastq.gz \
      $W/out/posclass/pc71_EXT_HCM31_${A}_RLB.tsv &
  [ -s $W/out/EXT_RVA100s_${A}_R1.fastq.gz ] && \
    timed pc_RLB EXT_RVA100s_$A python3 $SRC/scripts/posclass_paper.py EXT_RVA100s $A \
      $W/out/EXT_RVA100s_${A}_R1.fastq.gz $W/out/EXT_RVA100s_${A}_R1.fastq.gz \
      $W/out/posclass/pc71_EXT_RVA100s_${A}_RLB.tsv &
done
wait
log PHASE_C_DONE
echo SCORE71_DONE >> $LOG
