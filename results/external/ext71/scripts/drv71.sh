#!/bin/bash
# drv71.sh — ext71: x10_RLB/x11_RLB 実走（ext70 参照のみ・書込みは work/ext71 のみ）
# x10_RLB ＝ x10 本番 recipe（drv70_base.sh x_pair/x_single）の構造をそのまま RLB 配列に差替え
#   -j 4 -O 13 -e 0.1 -n 3・-g X{TSOF_RLB} -g X{TSOR_RLB} -g X{RT19}（-G 同）・-a {TSOR_RLB}X -a {TSOF_RLB}X -a {PCRR}X（-A 同）
# x11_RLB ＝ 同構造で -O 10 -e 0.05
set -u
SRC=work/ext70
W=work/ext71
LOG=$W/logs/run71.log
T=$W/times_run71.tsv
[ -s $T ] || printf 'step\tsample\tsec\trc\n' > $T
log(){ echo "[$(date '+%F %T')] $*" >> $LOG; }
timed(){ local tag=$1 s=$2; shift 2; local t0=$(date +%s); "$@" >> $LOG 2>&1; local rc=$?; local t1=$(date +%s)
  echo -e "$tag\t$s\t$((t1-t0))\t$rc" >> $T; log "$tag $s rc=$rc sec=$((t1-t0))"; [ $rc -ne 0 ] && return 1; return 0; }
mkdir -p $W/out $W/work $W/ctrlsub $W/score $W/logs $W/out/posclass

# RLB 配列確定値（ext70・fa/TSO2H2_paperRLB.fa md5 5df1aa801750de59121ae8a2d2368079 の 3 エントリ）
TSOF_RLB=GCTAATCATTGCTTTTTCGTGCGCCGCTTCAACATGGG   # fa TSO_fwd（38bp）
TSOR_RLB=CCCATGTTGAAGCGGCGCACGAAAAAGCAATGATTAGC   # fa TSO_RC（38bp＝TSOF_RLB の rc）
RT19=TTTTTCGTGCGCCGCTTCAAC                        # fa PRIMER_FWD25（RT 側 19bp）
PCRR=GTTGAAGCGGCGCACGAAAAA                        # rc(RT19)（-a/-A スロット用＝PCR 側）

x_pair(){ local S=$1 X=$2
  local O1=$W/out/${S}_${X}_R1.fastq.gz O2=$W/out/${S}_${X}_R2.fastq.gz
  [ -s $O1 ] && { log "X_SKIP $S $X"; return 0; }
  local O=13; local E=0.1
  [ $X = x11_RLB ] && { O=10; E=0.05; }
  timed trim_$X $S cutadapt -j 4 -O $O -e $E -n 3 \
    -g X${TSOF_RLB} -g X${TSOR_RLB} -g X${RT19} -G X${TSOF_RLB} -G X${TSOR_RLB} -G X${RT19} \
    -a ${TSOR_RLB}X -a ${TSOF_RLB}X -a ${PCRR}X -A ${TSOR_RLB}X -A ${TSOF_RLB}X -A ${PCRR}X \
    --quiet -o $O1 -p $O2 $SRC/fp_in/${S}_fp_R1.fastq.gz $SRC/fp_in/${S}_fp_R2.fastq.gz; }
x_single(){ local S=$1 X=$2
  local O1=$W/out/${S}_${X}_R1.fastq.gz
  [ -s $O1 ] && { log "X_SKIP $S $X"; return 0; }
  local O=13; local E=0.1
  [ $X = x11_RLB ] && { O=10; E=0.05; }
  timed trim_$X $S cutadapt -j 4 -O $O -e $E -n 3 \
    -g X${TSOF_RLB} -g X${TSOR_RLB} -g X${RT19} \
    -a ${TSOR_RLB}X -a ${TSOF_RLB}X -a ${PCRR}X \
    --quiet -o $O1 $SRC/fp_in/${S}_fp_R1.fastq.gz; }

log PHASE_X_START
( x_pair EXT_HCM31 x10_RLB; x_pair EXT_HCM31 x11_RLB ) &
( x_pair EXT_HCM107 x10_RLB; x_pair EXT_HCM107 x11_RLB ) &
( x_pair EXT_HCM11 x10_RLB; x_pair EXT_HCM11 x11_RLB ) &
( x_single EXT_RVA100s x10_RLB; x_single EXT_RVA100s x11_RLB ) &
( x_single EXT_RVA13s x10_RLB; x_single EXT_RVA13s x11_RLB ) &
( x_pair CTRL_100sI x10_RLB; x_pair CTRL_100sI x11_RLB ) &
( x_pair CTRL_13sI x10_RLB; x_pair CTRL_13sI x11_RLB ) &
wait
log PHASE_X_DONE
echo X10RLB_ALL_DONE >> $LOG
