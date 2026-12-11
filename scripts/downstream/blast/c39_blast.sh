#!/bin/bash
# c39_blast.sh — x11 × 2 run blast nt_viruses（run_samp22.sh / c32_blast.sh と完全同一 recipe・2 並列）
set -u
BASE=work/ext39
IMG=ngye/pafum:2.2.3b
NTV=/DB/blast-db/nt_viruses/nt_viruses
mkdir -p $BASE/blast
run_one(){
  local POOL=$1 ARM=$2
  local T0=$(date +%s)
  docker run --rm -v /home/ngsuser/DB:/DB -v /tmp:/tmp --entrypoint sh $IMG -c "
    cd $BASE/blast
    /opt/conda/envs/pafum-env/bin/blastn -query $BASE/fa/${POOL}_${ARM}_samp.fa -db $NTV \
      -num_threads 4 -evalue 1e-5 -qcov_hsp_perc 50 -perc_identity 70 -max_target_seqs 5 \
      -outfmt '6 qseqid sseqid pident length evalue bitscore slen qlen' \
      -out samp_${POOL}_${ARM}.tsv > samp_${POOL}_${ARM}.log 2>&1; echo blast rc=\$?
  " > $BASE/blast/samp_${POOL}_${ARM}_docker.log 2>&1
  local RC=$?
  echo "$POOL $ARM docker_rc=$RC sec=$(( $(date +%s) - T0 )) $(date '+%F %T')" >> $BASE/blast/run_samp.log
}
export -f run_one; export BASE IMG NTV
for job in "poolA x11" "poolB x11"; do run_one $job & done
wait
echo SAMPDONE >> $BASE/blast/run_samp.log
cat $BASE/blast/run_samp.log
