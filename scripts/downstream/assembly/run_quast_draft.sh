#!/bin/bash
# run_quast_draft.sh — QUAST 実行レシピ（案・再構築）
#   元スクリプト（ext28・.32:/tmp）は 2026-12-08 18:03 のホスト再起動で消去済み。
#   ローカル存档なし → 本スクリプトは internal evaluation record (2026-12-04) の実行記録からの再構築案。
#   記録: QUAST 5.2.0（python3.12 venv + pip install quast + setuptools shim・pip 版は -m/--min-contig）
#   主走 = メタゲノム・リファレス・サンプルごと 1 run で 4 アーム同時比較・-m 200・-t 12
#   感度 = -m 500。集計 = quast_<S>/report.txt → quast_metrics.tsv（40/40 mega_metrics と一致確認済み）
# 用法: TRIMS_DIR=/path/to/trims OUT_DIR=/path/to/quast_out SAMPLES="S1 S2 ..." ARMS="none x7" bash run_quast_draft.sh
set -u
: "${TRIMS_DIR:?}" "${OUT_DIR:?}" "${SAMPLES:?}"
ARMS="${ARMS:-none x7}"
mkdir -p "$OUT_DIR"
for S in $SAMPLES; do
  FAS=""
  for A in $ARMS; do
    FAS="$FAS $TRIMS_DIR/${S}_${A}_contigs.fa"
  done
  NAMES=$(for A in $ARMS; do printf '%s,' "$A"; done | sed 's/,$//')
  quast.py --meta -m "${QM:-200}" -t 12 -l "$NAMES" -o "$OUT_DIR/quast_${S}_"$(basename "$QM" 2>/dev/null || echo m200) $FAS
done
