#!/bin/bash
# k2_x10.sh — ext31: kraken2 x10 × 10 ラン（本番オプション完全一致・ext25 k2_rerun25.sh verbatim の入力のみ変更）
#   ＋ none × 10 追加ラン（u2c の none 側 confidence バンド解析用＝ ext25 は output.txt 削除済みで
#     root score が残っていない・ext26 c26_realband 手法は none 側 output が必須のため）
# x10 入力 = work/ext24/out/setB_<NB>_x10_R{1,2}.fastq.gz（ext24 完走済み trim 出力）
# none 入力 = fp（既存7=/tmp/tsoreal2/in・新規3=work/ext20/in・ext25 と同一入力）
# 出力 = work/ext31/k2runs/<S>_<arm>/（kraken2_output.txt 保存＋ kraken2_report.txt）
# 書き込み = work/ext31 のみ。逐次・docker 1 プロセスずつ。
set -u
BASE=work/ext31
IMG=ngye/pafum:2.2.3b
VOL="-v /home/ngsuser/DB:/DB -v /tmp:/tmp"
K2DB=/DB/kraken2-db/k2_pluspf_20260226
THREADS=4
RUNLOG=$BASE/logs/kraken2_x10_31.log
mkdir -p $BASE/k2runs $BASE/logs
SAMPLES="S20260175-T_S1_L001 S20260277-N_S1_L001 S20260283-T_S7_L001 S20260313-T_S37_L001 S20260289-C_S13_L001 NC_S96_L001 S20260176-F_S2_L001 S20260307-N_S31_L001 S20260308-N_S32_L001 S20260321-N_S45_L001"

for S in $SAMPLES; do
  NB=${S%_L001}
  for ARM in x10 none; do
    if [ $ARM = x10 ]; then
      # ext24/out の命名 = 既存 7 は NB（_L001 なし）・新規 3 は L001 付きのフル名
      case $NB in
        S20260307-N_S31|S20260308-N_S32|S20260321-N_S45) XR1=work/ext24/out/setB_${S}_x10_R1.fastq.gz ;;
        *) XR1=work/ext24/out/setB_${NB}_x10_R1.fastq.gz ;;
      esac
      R1=$XR1
      R2=${R1/_R1.fastq.gz/_R2.fastq.gz}
      if [ ! -f $R1 ] || [ ! -f $R2 ]; then
        echo "INPUT_MISSING $S $ARM R1=$R1 R2=$R2 $(date '+%F %T')" >> $RUNLOG
        echo "ABORT_INPUT $(date '+%F %T')" >> $RUNLOG
        exit 2
      fi
    else
      case $NB in
        S20260307-N_S31|S20260308-N_S32|S20260321-N_S45) IN_DIR=work/ext20/in ;;
        *) IN_DIR=/tmp/tsoreal2/in ;;
      esac
      R1=$IN_DIR/${S}_fp_R1.fastq.gz
      R2=$IN_DIR/${S}_fp_R2.fastq.gz
    fi
    O=$BASE/k2runs/${S}_${ARM}
    # 再開時 = 出力が既に揃っているランはスキップ
    if [ -s $O/kraken2_output.txt ] && [ -s $O/kraken2_report.txt ]; then
      echo "SKIP $S $ARM (output exists)" >> $RUNLOG
      continue
    fi
    mkdir -p $O
    echo "=== ${S} ${ARM} $(date '+%F %T')" >> $RUNLOG
    docker run --rm $VOL --entrypoint sh $IMG -c "
      cd $O && /opt/conda/envs/pafum-env/bin/kraken2 --db $K2DB --confidence 0.05 --threads $THREADS \
        --output kraken2_output.txt --report kraken2_report.txt --memory-mapping --paired $R1 $R2 > kraken2.log 2>&1
      echo \"kraken2 rc=\$?\" >> timing31.txt"
    rc=$?
    echo "k2 rc=$rc" >> $RUNLOG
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
