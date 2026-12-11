#!/bin/bash
# c26_k2real.sh — 実データ 40 ラン再走（本番オプション完全一致・ext13 k2_rerun.sh recipe verbatim）
# 書込み = work/ext26/real_runs/ のみ・kraken2_output.txt は保持（票列 root score 解析用）
set -u
B=work/ext26
IMG=ngye/pafum:2.2.3b
VOL="-v /home/ngsuser/DB:/DB -v /tmp:/tmp"
K2DB=/DB/kraken2-db/k2_pluspf_20260226
THREADS=4
RUNLOG=$B/kraken2_26real.log
mkdir -p $B/real_runs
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
    O=$B/real_runs/${S}__${ARM}
    mkdir -p $O
    echo "=== ${S} ${ARM} $(date '+%F %T')" >> $RUNLOG
    docker run --rm $VOL --entrypoint sh $IMG -c "
      cd $O && /opt/conda/envs/pafum-env/bin/kraken2 --db $K2DB --confidence 0.05 --threads $THREADS \
        --output kraken2_output.txt --report kraken2_report.txt --memory-mapping --paired $R1 $R2 > kraken2.log 2>&1
      echo \"kraken2 rc=\$?\" >> timing26.txt"
    rc=$?
    echo "k2 rc=$rc" >> $RUNLOG
    if [ $rc = 0 ] && [ -s $O/kraken2_output.txt ]; then
      echo "OK $S $ARM" >> $RUNLOG
    else
      echo "k2 FAILED rc=$rc $S $ARM" >> $RUNLOG; exit 1
    fi
  done
done
echo "ALL_DONE $(date '+%F %T')" >> $RUNLOG
tail -3 $RUNLOG
