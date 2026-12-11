#!/bin/bash
# verify_md5.sh — md5 実行前後一致検証: 全 run の src.md5 記録値 vs 現在のソース実渉値
# （trim ソース = ext6/out x7 群ファイル + tsoreal2/in none 20 ファイル）
set -u
BASE=work/ext10
ARM_SRC=work/ext6/out
IN=/tmp/tsoreal2/in
SAMPLES="20220010_S2_L001 20220011_S3_L001 20220012_S4_L001 NC_S96_L001 S20260175-T_S1_L001 S20260176-F_S2_L001 S20260277-N_S1_L001 S20260283-T_S7_L001 S20260289-C_S13_L001 S20260313-T_S37_L001"
NG=0; OK=0
echo "verify_md5 $(date '+%F %T')"
for S in $SAMPLES; do
  NB=${S%_L001}
  for ARM in none x7; do
    O=$BASE/runs/${S}__${ARM}
    [ -s $O/src.md5 ] || { echo "NG: no src.md5 $S $ARM"; NG=$((NG+1)); continue; }
    # src.md5 の記録: ソースパス → md5 を抽出し現在値と比較
    while read -r line; do
      set -- $line
      H=$1; P=$2
      case "$P" in
        "$ARM_SRC"/*|"$IN"/*) ;;
        *) continue ;;
      esac
      CUR=$(md5sum "$P" | awk '{print $1}')
      if [ "$CUR" = "$H" ]; then OK=$((OK+1));
      else echo "NG: $P recorded=$H current=$CUR ($S $ARM)"; NG=$((NG+1)); fi
    done < $O/src.md5
  done
done
echo "source md5 verify: OK=$OK NG=$NG"
# 全 40 ランの spades rc 集計
echo "=== spades rc per run ==="
for S in $SAMPLES; do
  for ARM in none x7; do
    O=$BASE/runs/${S}__${ARM}
    RC=$(grep -o "spades rc=[0-9]*" $O/timing.txt | head -1)
    BRC1=$(grep -o "blast_ntv rc=[0-9]*" $O/timing.txt | head -1)
    BRC2=$(grep -o "blast_autoref rc=[0-9]*" $O/timing.txt | head -1)
    echo "$S $ARM $RC $BRC1 $BRC2"
  done
done
