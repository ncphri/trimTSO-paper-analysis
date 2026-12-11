#!/bin/bash
# k2_c35.sh — ext35 §2: kraken2 再走（confidence 0 と 0.1）＝ redacted/x10/none × Set B 10 サンプル = 60 ラン
#   0.05 は既存 runs 再利用（E = ext25・x10/none = ext31）＝ 再走対象外
#   kraken2 オプション = ext25 k2_rerun25.sh / ext31 k2_x10.sh verbatim（本番完全一致）で
#     --confidence のみ <CONF> に変更
#   redacted 入力 = work/ext21/trim_out/<S>_redacted_R{1,2}.fastq.gz（ext25 と同一入力）
#   x10 入力 = work/ext24/out/setB_..._x10_R{1,2}.fastq.gz（ext31 と同一入力・命名規則どおり）
#   none 入力 = fp（ext25/31 と同一入力）
#   出力 = work/ext35/k2runs_c<CONF>/<S>_<arm>/（kraken2_output.txt ＋ kraken2_report.txt ＋ log）
#   逐次・docker 1 プロセスずつ・破壊的操作なし
set -u
CONF=$1   # 0 または 0.1
BASE=work/ext35
IMG=ngye/pafum:2.2.3b
VOL="-v /home/ngsuser/DB:/DB -v /tmp:/tmp"
K2DB=/DB/kraken2-db/k2_pluspf_20260226
THREADS=4
SAMPLES="S20260175-T_S1_L001 S20260277-N_S1_L001 S20260283-T_S7_L001 S20260313-T_S37_L001 S20260289-C_S13_L001 NC_S96_L001 S20260176-F_S2_L001 S20260307-N_S31_L001 S20260308-N_S32_L001 S20260321-N_S45_L001"
RUNLOG=$BASE/logs/kraken2_c${CONF}_35.log
mkdir -p $BASE/logs
: > $RUNLOG

for S in $SAMPLES; do
  NB=${S%_L001}
  for ARM in redacted x10 none; do
    case $ARM in
      redacted)
        R1=work/ext21/trim_out/${S}_redacted_R1.fastq.gz
        R2=work/ext21/trim_out/${S}_redacted_R2.fastq.gz
        ;;
      x10)
        case $NB in
          S20260307-N_S31|S20260308-N_S32|S20260321-N_S45) XR1=work/ext24/out/setB_${S}_x10_R1.fastq.gz ;;
          *) XR1=work/ext24/out/setB_${NB}_x10_R1.fastq.gz ;;
        esac
        R1=$XR1
        R2=${R1/_R1.fastq.gz/_R2.fastq.gz}
        ;;
      none)
        case $NB in
          S20260307-N_S31|S20260308-N_S32|S20260321-N_S45) IN_DIR=work/ext20/in ;;
          *) IN_DIR=/tmp/tsoreal2/in ;;
        esac
        R1=$IN_DIR/${S}_fp_R1.fastq.gz
        R2=$IN_DIR/${S}_fp_R2.fastq.gz
        ;;
    esac
    if [ ! -f "$R1" ] || [ ! -f "$R2" ]; then
      echo "INPUT_MISSING $S $ARM R1=$R1 R2=$R2 $(date '+%F %T')" >> $RUNLOG
      echo "ABORT_INPUT $(date '+%F %T')" >> $RUNLOG
      exit 2
    fi
    O=$BASE/k2runs_c${CONF}/${S}_${ARM}
    if [ -s $O/kraken2_output.txt ] && [ -s $O/kraken2_report.txt ]; then
      echo "SKIP $S $ARM (output exists)" >> $RUNLOG
      continue
    fi
    mkdir -p $O
    echo "=== ${S} ${ARM} conf=${CONF} $(date '+%F %T')" >> $RUNLOG
    docker run --rm $VOL --entrypoint sh $IMG -c "
      cd $O && /opt/conda/envs/pafum-env/bin/kraken2 --db $K2DB --confidence $CONF --threads $THREADS \
        --output kraken2_output.txt --report kraken2_report.txt --memory-mapping --paired $R1 $R2 > kraken2.log 2>&1
      echo \"kraken2 rc=\$?\" >> timing_c.txt"
    rc=$?
    echo "k2 rc=$rc conf=$CONF $S $ARM" >> $RUNLOG
    if [ $rc = 0 ] && [ -s $O/kraken2_output.txt ]; then
      echo "DONE $S $ARM" >> $RUNLOG
    else
      echo "k2 FAILED rc=$rc $S $ARM" >> $RUNLOG
      echo "ABORT $(date '+%F %T')" >> $RUNLOG
      exit 1
    fi
  done
done
echo "ALL_DONE $(date '+%F %T')" >> $RUNLOG
exit 0
