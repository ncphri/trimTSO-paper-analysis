#!/bin/bash
# k2_rerun.sh — ext13: kraken2 再走 40 ラン（10 サンプル × 4 アーム）＋ per-read 分類抽出＋変化集合抽出
# 元 = work/ext9/scripts/run_gf10.sh の kraken2 部分を verbatim（--unclassified-out のみ省略＝
#      未分類 fastq 出力を省くだけ・分類結果（--output）に影響しない）
# 書き込み = work/ext13 のみ。逐次・docker 1 プロセスずつ。
set -u
BASE=work/ext13
IMG=ngye/pafum:2.2.3b
VOL="-v /home/ngsuser/DB:/DB -v /tmp:/tmp"
K2DB=/DB/kraken2-db/k2_pluspf_20260226
THREADS=4
RUNLOG=$BASE/kraken2_rerun.log
mkdir -p $BASE/k2reads $BASE/diffs $BASE/reps $BASE/runs
SAMPLES="20220010_S2_L001 20220011_S3_L001 20220012_S4_L001 NC_S96_L001 S20260175-T_S1_L001 S20260176-F_S2_L001 S20260277-N_S1_L001 S20260283-T_S7_L001 S20260289-C_S13_L001 S20260313-T_S37_L001"

for S in $SAMPLES; do
  NB=${S%_L001}
  for ARM in none x7; do
    if [ $ARM = none ]; then
      R1=/tmp/tsoreal2/in/${S}_fp_R1.fastq.gz
      R2=/tmp/tsoreal2/in/${S}_fp_R2.fastq.gz
    else
      R1=work/ext6/out/${NB}_${ARM}_R1.fastq.gz
      R2=work/ext6/out/${NB}_${ARM}_R2.fastq.gz
    fi
    O=$BASE/runs/${S}__${ARM}
    mkdir -p $O
    echo "=== ${S} ${ARM} $(date '+%F %T')" >> $RUNLOG
    docker run --rm $VOL --entrypoint sh $IMG -c "
      cd $O && /opt/conda/envs/pafum-env/bin/kraken2 --db $K2DB --confidence 0.05 --threads $THREADS \
        --output kraken2_output.txt --report kraken2_report.txt --memory-mapping --paired $R1 $R2 > kraken2.log 2>&1
      echo \"kraken2 rc=\$?\" >> timing13.txt"
    rc=$?
    echo "k2 rc=$rc" >> $RUNLOG
    if [ $rc = 0 ] && [ -s $O/kraken2_output.txt ]; then
      python3 $BASE/scripts/k2parse.py $O $S $ARM >> $RUNLOG
      rm -f $O/kraken2_output.txt
    else
      echo "k2 FAILED rc=$rc $S $ARM" >> $RUNLOG
      exit 1
    fi
  done
  echo "--- diff $S $(date '+%F %T')" >> $RUNLOG
  python3 $BASE/scripts/k2diff.py $S >> $RUNLOG
  echo "--- diff done $(date '+%F %T')" >> $RUNLOG
done
echo "ALL_DONE $(date '+%F %T')" >> $RUNLOG
