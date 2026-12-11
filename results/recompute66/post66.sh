#!/bin/bash
# post66.sh — ext66 実行後 md5 ベースライン照合＋ audit66（16,378 手順再計算）＋ agg_stats66
set -u
W=work/ext66
LOG=$W/logs/post.log
log(){ echo "[$(date '+%F %T')] $*" >> $LOG; }
md5sum -c $W/baseline_pre.md5 > $W/baseline_post.md5 2>$W/baseline_post.err
log "baseline_post rc=$? ok=$(grep -c ': OK' $W/baseline_post.md5) fail=$(grep -cv ': OK' $W/baseline_post.md5) errbytes=$(wc -c < $W/baseline_post.err)"
cd $W
python3 $W/scripts/rebuild_score66.py > $W/logs/rebuild_score.out 2>&1
log "rebuild_score66 rc=$?"
python3 $W/scripts/audit66.py > $W/logs/audit66.out 2>&1
log "audit66 rc=$?"
python3 $W/scripts/agg_stats66.py > $W/logs/agg66.out 2>&1
log "agg_stats66 rc=$?"
echo POST66_DONE
