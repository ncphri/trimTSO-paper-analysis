#!/bin/bash
# trim_p.sh — trimTSO 実行ラッパー
#   出典 = work/ext60/scripts/drv60_pool.sh の trimTSO 行（drv51/drv58 verbatim レシピ）から
#   コマンドのみ抽出。本番オプション完全一致 = -l 0 -r -p -t 4・アダプタ = TSO2H2.fa。
#   バイナリ = 公開の trimTSO ビルド（ツールリポジトリのタグ付きビルド・README 参照）。
#   開発ビルド系の出典・md5 記録は内部アーカイブに保持（2026-12-11 公開版から削除）。
# 用法: trim_p.sh <trimTSO> <IN1> <IN2> <OUT1_prefix> <OUT2_prefix> <TS_prefix> <TSO2H2.fa>
set -u
PB=$1; IN1=$2; IN2=$3; O1=$4; O2=$5; OTS=$6; FA=$7
"$PB" -i "$IN1" -I "$IN2" -o "$O1" -O "$O2" -s "$OTS" -f "$FA" -l 0 -r -p -t 4
