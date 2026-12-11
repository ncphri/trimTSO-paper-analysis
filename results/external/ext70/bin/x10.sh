#!/bin/bash
# x10.sh — x10 = x9 recipe（drv1130_16_x9.sh と同一の cutadapt 引数）＋ 3' 側に 2 行追加:
#   -a ${P25R}X -A ${P25R}X
#   P25  = AAGCAGTGGTATCAACGCAGAGTAC = TSOF[:25] = primer25（x9 で 5' 側に追加済）
#   P25R = GTACTCTGCGTTGATACCACTGCTT = rc(primer25) = TSOR[5:30]（配列実渀で正体確定）
# 用法: x10.sh <IN1> <IN2> <OUT1> <OUT2>  （本番オプション完全一致: -j 4 -O 13 -e 0.1 -n 3 --quiet）
set -u
TSOF=AAGCAGTGGTATCAACGCAGAGTACATGGG
TSOR=CCCATGTACTCTGCGTTGATACCACTGCTT
TSOF25=AAGCAGTGGTATCAACGCAGAGTAC
P25R=GTACTCTGCGTTGATACCACTGCTT
cutadapt -j 4 -O 13 -e 0.1 -n 3 \
  -g X${TSOF} -g X${TSOR} -g X${TSOF25} -G X${TSOF} -G X${TSOR} -G X${TSOF25} \
  -a ${TSOR}X -a ${TSOF}X -a ${P25R}X -A ${TSOR}X -A ${TSOF}X -A ${P25R}X \
  --quiet -o "$3" -p "$4" "$1" "$2"
