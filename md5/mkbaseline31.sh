#!/bin/bash
# mkbaseline31.sh — ext31: 参照のみ領域の md5 ベースライン（実行前後一致確認用）
# 用法: mkbaseline31.sh <outfile.md5>
set -u
OUT=$1
{
  # x10 trim 入力（ext24・20 ファイル）
  ls work/ext24/out/setB_*_x10_R*.fastq.gz
  # ext24 既存成果物（x9/x10 metrics）
  ls work/ext24/out/metrics_setB.tsv work/ext24/out/setB_summary.tsv
  # サンプル一覧
  ls work/ext20/new10_samples.tsv
  # none fp 入力（新規3）
  ls work/ext20/in/S20260307-N_S31_L001_fp_R1.fastq.gz work/ext20/in/S20260307-N_S31_L001_fp_R2.fastq.gz
  ls work/ext20/in/S20260308-N_S32_L001_fp_R1.fastq.gz work/ext20/in/S20260308-N_S32_L001_fp_R2.fastq.gz
  ls work/ext20/in/S20260321-N_S45_L001_fp_R1.fastq.gz work/ext20/in/S20260321-N_S45_L001_fp_R2.fastq.gz
  # none fp 入力（既存7）
  for S in S20260175-T_S1 S20260277-N_S1 S20260283-T_S7 S20260313-T_S37 S20260289-C_S13 NC_S96 S20260176-F_S2; do
    ls /tmp/tsoreal2/in/${S}_L001_fp_R1.fastq.gz /tmp/tsoreal2/in/${S}_L001_fp_R2.fastq.gz 2>/dev/null
  done
  # ext25 既存成果物（突合対象・全ファイル）
  ls work/ext25/out/*
  ls work/ext25/k2reads/*
  find work/ext25/runs -maxdepth 2 -type f | sort
  ls work/ext25/logs/* work/ext25/scripts/* 2>/dev/null
  # 流用元スクリプト
  ls work/ext13/scripts/* work/ext26/scripts/* 2>/dev/null
  ls work/ext6/run_eb1129.py 2>/dev/null
} | sort -u | xargs md5sum > "$OUT" 2>work/ext31/logs/mkbaseline.err
echo "baseline lines: $(wc -l < "$OUT") -> $OUT"
grep -c "NO ANSWER\|MISSING\|: No such" "$OUT" 2>/dev/null
head -5 work/ext31/logs/mkbaseline.err
exit 0
