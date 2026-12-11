#!/bin/bash
# x7.sh — x7 arm（cutadapt 最良レシピ）実行ラッパー
#   出典 = internal evaluation record (2026-11-27)「■ x7 構成（提示、cutadapt 4.4、synth8/S39 同一）」verbatim。
#   x10 = この x7 に primer25（-g/-G X${TSOF25}）と 3' 側 P25R（-a/-A ${P25R}X）を追加したレシピ。
# 用法: x7.sh <IN1> <IN2> <OUT1> <OUT2>
set -u
TSOF=AAGCAGTGGTATCAACGCAGAGTACATGGG
TSOR=CCCATGTACTCTGCGTTGATACCACTGCTT
cutadapt -j 4 -O 13 -e 0.1 -n 3 \
  -g X${TSOF} -g X${TSOR} -G X${TSOF} -G X${TSOR} \
  -a ${TSOR}X -a ${TSOF}X -A ${TSOR}X -A ${TSOF}X \
  --quiet -o "$3" -p "$4" "$1" "$2"
