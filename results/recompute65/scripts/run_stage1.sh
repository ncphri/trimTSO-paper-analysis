#!/bin/bash
# ext65 stage1: hisat2 human removal (raw fastq, pair-level)
# write target: work/ext65 only. raw dirs read-only.
set -o pipefail
source /home/ngsuser/miniforge3/etc/profile.d/conda.sh
conda activate metagenome_virus-assembly
O=work/ext65
IDX=/home/ngsuser/DB/HISAT2/human/human_hisat2
D23=/home/ngsuser/Documents/230327Fastq
D14=/home/ngsuser/Documents/261014Fastq
D29=/home/ngsuser/Documents/261029Fastq
rawdir(){ case "$1" in 2022001*) echo $D23;; NC_S96|S20260175-T_S1|S20260176-F_S2) echo $D14;; *) echo $D29;; esac; }
LIBS="20220010_S2 20220011_S3 20220012_S4 NC_S96 S20260175-T_S1 S20260176-F_S2 S20260277-N_S1 S20260283-T_S7 S20260289-C_S13 S20260299-U_S23 S20260307-N_S31 S20260308-N_S32 S20260313-T_S37 S20260318-T_S42 S20260320-T_S44 S20260321-N_S45"
mkdir -p $O/logs $O/ht2 $O/final $O/k2 $O/out $O/scripts
TSV=$O/out/stage1_rc.tsv
for S in $LIBS; do
  [ -s $O/ht2/${S}_R1.clean.fastq.gz ] && { echo -e "$S\tSKIP_DONE\t0"; continue; }
  RD=$(rawdir $S)
  R1=$RD/${S}_L001_R1_001.fastq.gz
  R2=$RD/${S}_L001_R2_001.fastq.gz
  t0=$(date +%s)
  # mapped alignment records only (--no-unal); QNAME of either mate mapped -> pair removed
  hisat2 -p 16 -x $IDX -1 $R1 -2 $R2 --no-unal -S - 2> $O/logs/ht2_$S.log \
    | awk 'NR>1 && $3!="*"{print $1}' | LC_ALL=C sort -u > $O/ht2/$S.mapped_names
  rc1=$?
  grep -q "overall alignment rate" $O/logs/ht2_$S.log || rc1=98
  rc2=99
  if [ $rc1 -eq 0 ]; then
    python3 $O/scripts/fastq_filter_excl.py $O/ht2/$S.mapped_names $R1 $R2 \
      $O/ht2/${S}_R1.clean.fastq.gz $O/ht2/${S}_R2.clean.fastq.gz $O/ht2/$S.filter_stats.tsv \
      > $O/logs/filter_$S.log 2>&1
    rc2=$?
  fi
  rc=$([ $rc1 -eq 0 ] && [ $rc2 -eq 0 ] && echo 0 || echo "rc1=$rc1;rc2=$rc2")
  echo -e "$S\t$rc\t$(( $(date +%s) - t0 ))s" >> $TSV
done
echo STAGE1_ALL_DONE
