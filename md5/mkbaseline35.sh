#!/bin/bash
# mkbaseline35.sh — ext35: 参照のみ領域の md5 ベースライン（実行前後一致確認用）
# 用法: mkbaseline35.sh <outfile.md5>
set -u
OUT=$1
{
  # ext31 既存成果物（k2reads/realreads/out/scripts・k2runs output）
  ls work/ext31/k2reads/*
  ls work/ext31/realreads/*
  ls work/ext31/out/*
  ls work/ext31/scripts/*
  find work/ext31/k2runs -maxdepth 2 -type f | sort
  # ext25 既存成果物（E k2reads＋統計表）
  ls work/ext25/out/*
  ls work/ext25/k2reads/*
  ls work/ext25/scripts/* 2>/dev/null
  # E trim 入力（ext21・kraken2 0/0.1 再走の入力）
  ls work/ext21/trim_out/*_redacted_R1.fastq.gz work/ext21/trim_out/*_redacted_R2.fastq.gz
  # x10 trim 入力（ext24）
  ls work/ext24/out/setB_*_x10_R*.fastq.gz
  # none fp 入力（新規3）
  ls work/ext20/in/*_fp_R1.fastq.gz work/ext20/in/*_fp_R2.fastq.gz
  # none fp 入力（既存7）
  for S in S20260175-T_S1 S20260277-N_S1 S20260283-T_S7 S20260313-T_S37 S20260289-C_S13 NC_S96 S20260176-F_S2; do
    ls /tmp/tsoreal2/in/${S}_L001_fp_R1.fastq.gz /tmp/tsoreal2/in/${S}_L001_fp_R2.fastq.gz 2>/dev/null
  done
  # BLAST recipe 流用元（ext22 スクリプト＋ nt_viruses DB nal＋ taxdump）
  ls work/ext22/scripts/*
  ls DB/blast-db/nt_viruses/nt_viruses.nal DB/blast-db/nt_viruses/nt_viruses.00.nhr DB/blast-db/nt_viruses/nt_viruses.01.nhr
  ls DB/blast-db/taxdump/nodes.dmp DB/blast-db/taxdump/names.dmp
  # kraken2 DB（104G・md5 対象外・既知の例外）＝ hash.k2d のみ別ファイルに size+mtime 記録
} | sort -u | xargs md5sum > "$OUT" 2>work/ext35/logs/mkbaseline.err
ls -l DB/kraken2-db/k2_pluspf_20260226/hash.k2d > ${OUT%.md5}.dbstat.txt 2>/dev/null
echo "baseline lines: $(wc -l < "$OUT") -> $OUT"
head -5 work/ext35/logs/mkbaseline.err
exit 0
