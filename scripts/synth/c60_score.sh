#!/bin/bash
# c60_score.sh — ext60 Phase E: 新基準採点（score51 verbatim）× 3 pools × 4 アーム
#   新基準 = 完全正解＋判別不能統合（over_indist = 食べ塩基がアダプタ継続と完全一致）・両側同一適用
#   出力 = score60_poolJ{orig,2,3}_{types,overall,micro_eaten,other_examples}.tsv
set -u
W=work/ext60
S=$W/score; mkdir -p $S
LOG=$W/logs/score.log; T=$W/times_score.tsv
: > $LOG; [ -s $T ] || printf 'pool\tsec\trc\n' > $T
for POOL in poolJ poolJ2 poolJ3; do
  case $POOL in
    poolJ) TAG=orig;;
    *) TAG=$POOL;;
  esac
  if [ ! -s $S/score60_poolJ${TAG}_overall.tsv ]; then
    T0=$(date +%s)
    python3 $W/scripts/score51.py $POOL $W/$POOL/truth_$POOL.tsv $S/score60_poolJ${TAG} \
      none:$W/trims/$POOL trimTSO:$W/trims/$POOL x10:$W/trims/$POOL x11:$W/trims/$POOL > $S/score60_poolJ${TAG}.out 2>&1
    rc=$?
    T1=$(date +%s)
    echo -e "$POOL\t$((T1-T0))\t$rc" >> $T
    echo "[$(date '+%F %T')] SCORE $POOL rc=$rc sec=$((T1-T0))" >> $LOG
    [ $rc -ne 0 ] && { echo "SCORE_FAILED $POOL"; exit 1; }
  fi
done
cat $T
for F in $S/score60_poolJ*_overall.tsv; do echo "== $F"; cat $F; done
