#!/bin/bash
# ext65 stage2: kraken2 eukaryote removal (on hisat2-clean pairs, pair-level)
# recipe verbatim ext25/31/40/47: DB k2_pluspf_20260226 --confidence 0.05 --threads 4 --memory-mapping --paired
set -o pipefail
source /home/ngsuser/miniforge3/etc/profile.d/conda.sh
conda activate metagenome_virus-assembly
O=work/ext65
DB=/home/ngsuser/DB/kraken2-db/k2_pluspf_20260226
LIBS="20220010_S2 20220011_S3 20220012_S4 NC_S96 S20260175-T_S1 S20260176-F_S2 S20260277-N_S1 S20260283-T_S7 S20260289-C_S13 S20260299-U_S23 S20260307-N_S31 S20260308-N_S32 S20260313-T_S37 S20260318-T_S42 S20260320-T_S44 S20260321-N_S45"
TSV=$O/out/stage2_rc.tsv
for S in $LIBS; do
  [ -s $O/final/${S}_R1.pub.fastq.gz ] && { echo -e "$S\tSKIP_DONE\t0" >> $TSV; continue; }
  [ -s $O/ht2/${S}_R1.clean.fastq.gz ] || { echo -e "$S\tNO_STAGE1_INPUT\t9" >> $TSV; continue; }
  t0=$(date +%s)
  kraken2 --db $DB --paired --confidence 0.05 --threads 4 --memory-mapping \
    $O/ht2/${S}_R1.clean.fastq.gz $O/ht2/${S}_R2.clean.fastq.gz \
    --output $O/k2/$S.kraken_out.txt --report $O/k2/$S.report.txt \
    > $O/logs/k2_$S.log 2>&1
  rc1=$?
  rc2=99; rc3=99
  if [ $rc1 -eq 0 ]; then
    python3 $O/scripts/k2_euk_pairs.py $DB/nodes.dmp $O/k2/$S.kraken_out.txt \
      $O/k2/$S.euk_names.txt $O/k2/$S.euk_stats.tsv >> $O/logs/euk_$S.log 2>&1
    rc2=$?
  fi
  if [ $rc2 -eq 0 ]; then
    python3 $O/scripts/fastq_filter_excl.py $O/k2/$S.euk_names.txt \
      $O/ht2/${S}_R1.clean.fastq.gz $O/ht2/${S}_R2.clean.fastq.gz \
      $O/final/${S}_R1.pub.fastq.gz $O/final/${S}_R2.pub.fastq.gz \
      $O/final/$S.filter_stats.tsv >> $O/logs/finalfilter_$S.log 2>&1
    rc3=$?
  fi
  rc=$([ $rc1 -eq 0 ] && [ $rc2 -eq 0 ] && [ $rc3 -eq 0 ] && echo 0 || echo "rc1=$rc1;rc2=$rc2;rc3=$rc3")
  echo -e "$S\t$rc\t$(( $(date +%s) - t0 ))s" >> $TSV
done
echo STAGE2_ALL_DONE
