#!/bin/bash
# c60_fp.sh — ext60 Phase B: 元10 fp 再生成（ext20/51/58 recipe verbatim）＋ 58 fp_in 交差 md5
#   scan19 が必要とする元10（2022×3＋261014×3＋261029×4）の fp を 58 と同一 recipe で再走。
#   58 の fp_in（Set B 10＝元7＋新3）と 7 共通サンプルの md5 を突合（fastp 再現性の直接検証）。
set -u
W=work/ext60
RAW14=/home/ngsuser/Documents/261014Fastq
RAW23=/home/ngsuser/Documents/230327Fastq
RAW29=/home/ngsuser/Documents/261029Fastq
ADAP=$RAW29/analysis/adapters/PaFuM2_adapters_noTSO.fa
F=$W/fp_in; mkdir -p $F
LOG=$W/logs/fp.log; T=$W/times_fp.tsv
: > $LOG; [ -s $T ] || printf 'sample\tsec\trc\n' > $T
run(){ local tag=$1; shift; local t0=$(date +%s); "$@" >> $LOG 2>&1; local rc=$?; local t1=$(date +%s)
  echo -e "$tag\t$((t1-t0))\t$rc" >> $T; echo "[$(date '+%F %T')] $tag rc=$rc sec=$((t1-t0))" >> $LOG
  [ $rc -ne 0 ] && { echo "FP_FAILED $tag" >> $LOG; return 1; }; return 0; }

# label|rawベース（scan19 SAMPLES の順・全 10 本）
cat > $W/fp_samples.tsv <<EOF
S20260175-T_S1_L001|$RAW14/S20260175-T_S1_L001
S20260277-N_S1_L001|$RAW29/S20260277-N_S1_L001
S20260283-T_S7_L001|$RAW29/S20260283-T_S7_L001
S20260313-T_S37_L001|$RAW29/S20260313-T_S37_L001
S20260289-C_S13_L001|$RAW29/S20260289-C_S13_L001
NC_S96_L001|$RAW14/NC_S96_L001
S20260176-F_S2_L001|$RAW14/S20260176-F_S2_L001
20220010_S2_L001|$RAW23/20220010_S2_L001
20220011_S3_L001|$RAW23/20220011_S3_L001
20220012_S4_L001|$RAW23/20220012_S4_L001
EOF

/usr/local/bin/fastp --version >> $LOG 2>&1
while IFS='|' read -r S BASE; do
  F1=$F/${S}_fp_R1.fastq.gz; F2=$F/${S}_fp_R2.fastq.gz
  if [ ! -s $F1 ]; then
    run fastp_$S /usr/local/bin/fastp -i ${BASE}_R1_001.fastq.gz -I ${BASE}_R2_001.fastq.gz \
      -o $F1 -O $F2 --thread 6 --low_complexity_filter --adapter_fasta $ADAP \
      -5 -3 -M 30 -q 30 -u 25 --length_required 50 --trim_poly_g \
      -h $F/${S}_fp.html -j $F/${S}_fp.json || { echo FP_FAILED $S; exit 1; }
  fi
done < $W/fp_samples.tsv

# ── 58 fp_in との交差 md5（7 共通サンプル＝元7）──
mkdir -p $W/out
: > $W/out/fp_cross58.txt
for SNB in S20260175-T_S1 S20260277-N_S1 S20260283-T_S7 S20260313-T_S37 S20260289-C_S13 NC_S96 S20260176-F_S2; do
  for M in R1 R2; do
    h60=$(md5sum $W/fp_in/${SNB}_L001_fp_${M}.fastq.gz | cut -d' ' -f1)
    h58=$(md5sum work/ext58/fp_in/${SNB}_fp_${M}.fastq.gz | cut -d' ' -f1)
    V=$([ "$h60" = "$h58" ] && echo EQ || echo DIFF)
    n60=$(zcat $W/fp_in/${SNB}_L001_fp_${M}.fastq.gz | grep -c '^@')
    echo -e "$SNB\t$M\t$h60\t$h58\t$V\tfp_reads=$n60" >> $W/out/fp_cross58.txt
  done
done
cat $W/out/fp_cross58.txt
echo FP_PHASE_DONE >> $LOG
