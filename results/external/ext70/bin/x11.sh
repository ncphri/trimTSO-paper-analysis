#!/bin/bash
# x11.sh — x11 = x10 recipe（work/ext24/scripts/x10.sh md5 02349d83bc82f5413c265ecf2ee76e66）に
#   対して -O 13→10・-e 0.1→0.05 のみ変更（・他引数一切変更なし）。
#   旧版比較対照（development-build comparison wrapper (redacted)）の一致条件（-m 10・-n 0.05 デフォルト）に cutadapt 側を揃えた比較相手。
# 用法: x11.sh <IN1> <IN2> <OUT1> <OUT2>  （本番オプション完全一致 + 明示 -O/-e 変更: -j 4 -O 10 -e 0.05 -n 3 --quiet）
set -u
TSOF=AAGCAGTGGTATCAACGCAGAGTACATGGG
TSOR=CCCATGTACTCTGCGTTGATACCACTGCTT
TSOF25=AAGCAGTGGTATCAACGCAGAGTAC
P25R=GTACTCTGCGTTGATACCACTGCTT
cutadapt -j 4 -O 10 -e 0.05 -n 3 \
  -g X${TSOF} -g X${TSOR} -g X${TSOF25} -G X${TSOF} -G X${TSOR} -G X${TSOF25} \
  -a ${TSOR}X -a ${TSOF}X -a ${P25R}X -A ${TSOR}X -A ${TSOF}X -A ${P25R}X \
  --quiet -o "$3" -p "$4" "$1" "$2"
