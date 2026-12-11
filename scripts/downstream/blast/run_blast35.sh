#!/bin/bash
# run_blast35.sh — ext35 §1: ウイルス系 u2c（Set B fp 配列・mate1/mate2）を nt_viruses に blastn
# recipe = ext22 run_blast22.sh verbatim（= 本番 run_prod10.sh blast_ntv と完全一致）
#   docker ngye/pafum:2.2.3b /opt/conda/envs/pafum-env/bin/blastn
#   -db /DB/blast-db/nt_viruses/nt_viruses -num_threads 4 -evalue 1e-5
#   -qcov_hsp_perc 50 -perc_identity 70 -max_target_seqs 5
#   -outfmt '6 qseqid sseqid pident length evalue bitscore slen qlen'
# 実行 = サンプル別 1 run/サンプル・最大 2 コンテナ並列（各 4 スレッド）・逐次待ち
# 書込み = work/ext35/ のみ・docker stop 等の破壊的操作なし
set -u
BASE=work/ext35
IMG=ngye/pafum:2.2.3b
VOL="-v /home/ngsuser/DB:/DB -v /tmp:/tmp"
NTV=/DB/blast-db/nt_viruses/nt_viruses
THREADS=4
SAMPLES="S20260175-T_S1_L001 S20260277-N_S1_L001 S20260283-T_S7_L001 S20260313-T_S37_L001 S20260289-C_S13_L001 NC_S96_L001 S20260176-F_S2_L001 S20260307-N_S31_L001 S20260308-N_S32_L001 S20260321-N_S45_L001"
RUNLOG=$BASE/blast/run35.log
: > $RUNLOG

run_one() {
  local S=$1
  local FA1=$BASE/blast/${S}_virm1.fa
  local FA2=$BASE/blast/${S}_virm2.fa
  if [ ! -s "$FA1" ] && [ ! -s "$FA2" ]; then
    echo "SKIP $S (no viral u2c fasta)" >> $RUNLOG
    return
  fi
  cat $FA1 $FA2 > $BASE/blast/${S}_vir.fa
  local T0=$(date +%s)
  docker run --rm $VOL --entrypoint sh $IMG -c "
    cd $BASE/blast
    /opt/conda/envs/pafum-env/bin/blastn -query ${S}_vir.fa -db $NTV \
      -num_threads $THREADS -evalue 1e-5 -qcov_hsp_perc 50 -perc_identity 70 -max_target_seqs 5 \
      -outfmt '6 qseqid sseqid pident length evalue bitscore slen qlen' \
      -out ${S}_vir_ntv.tsv > ${S}_vir_ntv.log 2>&1; echo inner_blast_rc=\$?" >> $BASE/blast/${S}_vir_docker.log 2>&1
  local RC=$?
  echo "$S docker_rc=$RC sec=$(( $(date +%s) - T0 )) $(date '+%F %T')" >> $RUNLOG
}

NPID=0
for S in $SAMPLES; do
  run_one "$S" &
  NPID=$((NPID+1))
  if [ $NPID -ge 2 ]; then
    wait -n 2>/dev/null || wait
    NPID=$((NPID-1))
  fi
done
wait
echo "ALL_DONE $(date '+%F %T')" >> $RUNLOG
exit 0
