#!/bin/bash
# md5gate55.sh — ext55 md5 ベースライン（参照のみ既存領域）: md5gate55.sh <pre|post>
#   = ext51 の md5gate51.sh 対象（既存95ファイル）＋ ext51 成果物（流用する入力・基準出力）
set -u
W=work/ext55
OUT=$W/md5_${1}.txt
{
  ls -1 work/ext33/poolJ/ | sed 's|^|work/ext33/poolJ/|'
  ls -1 work/ext33/trims/poolJ/ | sed 's|^|work/ext33/trims/poolJ/|'
  ls -1 work/ext38/trims/poolJ/ | sed 's|^|work/ext38/trims/poolJ/|'
  ls -1 work/ext46/trims/poolJ/ | sed 's|^|work/ext46/trims/poolJ/|'
  echo /tmp/syn7/TSO2.fa work/ext43/work/TSO2H2.fa
  echo work/ext19/real_insert_hist.tsv
  ls -1 work/ext19/genomes/*.fa
  echo work/ext24/scripts/x10.sh work/ext38/scripts/x11.sh
  echo work/ext6/run_eb1129.py work/ext24/scripts/posclass24.py
  echo work/ext33/scripts/gen33.py work/ext33/scripts/score33.py work/ext42/bdecomp42.py
  echo work/ext33/score33_poolJ_types.tsv work/ext46/score46_poolJ_types.tsv
  echo work/ext42/btype_totals.tsv
  ls -1 work/ext20/in/*_fp_R[12].fastq.gz
  echo Documents/261029Fastq/analysis/adapters/PaFuM2_adapters_noTSO.fa
  for s in S20260320-T_S44_L001 S20260318-T_S42_L001 S20260299-U_S23_L001; do
    echo Documents/261029Fastq/${s}_R1_001.fastq.gz
    echo Documents/261029Fastq/${s}_R2_001.fastq.gz
  done
  # ext51 成果物（流用する入力・基準出力＝読み取りのみ）
  for d in poolJ2 poolJ3; do ls -1 work/ext51/$d/ | sed "s|^|work/ext51/$d/|"; done
  for d in poolJ2 poolJ3; do ls -1 work/ext51/trims/$d/ | sed "s|^|work/ext51/trims/$d/|"; done
  ls -1 work/ext51/real_in/*_fp_R[12].fastq.gz
  ls -1 work/ext51/out_real/ | sed 's|^|work/ext51/out_real/|'
  ls -1 work/ext51/battery/ | sed 's|^|work/ext51/battery/|'
  ls -1 work/ext51/ | grep '^score51_' | sed 's|^|work/ext51/|'
  echo work/ext51/battery_summary51.tsv work/ext51/out/posclass51_counts.tsv
  echo work/ext51/scripts/score51.py work/ext51/scripts/posclass51.py work/ext51/scripts/run_eb1129.py
} | sort -u > $W/baseline_files.txt
md5sum $(cat $W/baseline_files.txt) > $OUT 2> $W/md5_${1}.err
echo "MD5_${1}_N=$(wc -l < $OUT) rc=$? errbytes=$(wc -c < $W/md5_${1}.err)"
