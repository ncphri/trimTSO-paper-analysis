#!/bin/bash
# mkbaseline40.sh — ext40: 参照のみ領域の md5 ベースライン（実行前後一致確認用）
# 用法: mkbaseline40.sh <outfile.md5>
set -u
OUT=$1
{
  # x11 trim 入力（ext38・setB 20 + orig 20）
  ls work/ext38/out/setB_*_x11_R*.fastq.gz
  ls work/ext38/out/orig_*_x11_R*.fastq.gz
  # ext38 既存成果物（battery metrics）
  ls work/ext38/metrics_setB38.tsv work/ext38/metrics_orig38.tsv work/ext38/summary38.txt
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
  # orig10 fp 入力（fate 用・838 ペア照合対象）
  for S in 20220010_S2 20220011_S3 20220012_S4 NC_S96 S20260175-T_S1 S20260176-F_S2 S20260277-N_S1 S20260283-T_S7 S20260289-C_S13 S20260313-T_S37; do
    ls /tmp/tsoreal2/in/${S}_L001_fp_R1.fastq.gz /tmp/tsoreal2/in/${S}_L001_fp_R2.fastq.gz 2>/dev/null
  done
  # redacted 出力 orig10（fate 用・ext6）
  for S in 20220010_S2 20220011_S3 20220012_S4 NC_S96 S20260175-T_S1 S20260176-F_S2 S20260277-N_S1 S20260283-T_S7 S20260289-C_S13 S20260313-T_S37; do
    ls work/ext6/out/${S}_redacted_R1.fastq.gz work/ext6/out/${S}_redacted_R2.fastq.gz 2>/dev/null
  done
  # ext25 既存成果物（突合対象・全ファイル）
  ls work/ext25/out/*
  ls work/ext25/k2reads/*
  ls work/ext25/logs/* work/ext25/scripts/* 2>/dev/null
  # ext31 既存成果物（突合対象・全ファイル）
  ls work/ext31/out/*
  ls work/ext31/k2reads/*
  ls work/ext31/realreads/*
  ls work/ext31/logs/* work/ext31/scripts/* 2>/dev/null
  # ext36 既存成果物（lost 中身の参照先）
  ls work/ext36/out/* work/ext36/scripts/* 2>/dev/null
  # ext24 既存（x9/x10 metrics + setB trim 出力）
  ls work/ext24/out/metrics_setB.tsv work/ext24/out/setB_summary.tsv
  ls work/ext24/out/setB_*_x9_R*.fastq.gz work/ext24/out/setB_*_x10_R*.fastq.gz
  # 流用元スクリプト
  ls work/ext13/scripts/* work/ext26/scripts/* 2>/dev/null
  ls work/ext6/run_eb1129.py 2>/dev/null
} | sort -u | xargs md5sum > "$OUT" 2>work/ext40/logs/mkbaseline.err
echo "baseline lines: $(wc -l < "$OUT") -> $OUT"
grep -c "MISSING\|No such" "$OUT" 2>/dev/null
head -5 work/ext40/logs/mkbaseline.err
exit 0
