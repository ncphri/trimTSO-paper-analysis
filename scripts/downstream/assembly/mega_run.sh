#!/bin/bash
# mega_run.sh — megahit 4 アーム × 10 サンプル実走（ext12・逐次 1 プロセス）
# 入力 = ext10 と同一の trim 入力（none: /tmp/tsoreal2/in fp pass-through・x7: work/ext6/out §13.34 既存 copy・トリム再走一切なし）
# megahit = ホスト /usr/bin/megahit v1.2.9 --presets meta-sensitive -t 12 --min-contig-len 200
#   （前例 t10/T9 系は --min-contig-len 500・EBV 394bp contig 判定のため 200 にした差分はノートに記録）
# 出力先 = work/ext12/mega_runs のみ新規・megahit 中間ファイルは contig 抽出後に削除
# 既存領域は読取のみ・md5 ベースライン実行前後一致確認
set -u
BASE=work/ext12
ARM_SRC=work/ext6/out
IN=/tmp/tsoreal2/in
THREADS=12
METRICS=$BASE/mega_metrics.tsv
RUNLOG=$BASE/mega_run.log
ORDER_FILE=$1   # サンプル:アーム 実行順リスト

mkdir -p $BASE/mega_runs
[ -s $METRICS ] || echo -e "sample\tarm\tmegahit_rc\tinput_pairs\tcontigs\tN50\tmax\tmean_len\ttotal_len\tsec" > $METRICS
log(){ echo "[$(date '+%F %T')] $*" >> $RUNLOG; }

run_one(){
  local S=$1 ARM=$2
  local ARM_ID=${S}_${ARM}
  local O=$BASE/mega_runs/${S}__${ARM}
  mkdir -p $O; : > $O/timing.txt
  log "START $S $ARM"
  local T0=$(date +%s)
  # --- 入力 copy ＋ md5 一致確認（毎回）---
  local SRC1 SRC2
  if [ $ARM = none ]; then
    SRC1=$IN/${S}_fp_R1.fastq.gz; SRC2=$IN/${S}_fp_R2.fastq.gz
  else
    local NB=${S%_L001}
    SRC1=$ARM_SRC/${NB}_${ARM}_R1.fastq.gz; SRC2=$ARM_SRC/${NB}_${ARM}_R2.fastq.gz
  fi
  if [ ! -s $SRC1 ] || [ ! -s $SRC2 ]; then
    log "MISSING input $S $ARM"; echo "noinput" >> $O/timing.txt; return 1
  fi
  cp $SRC1 $O/R1.fastq.gz; cp $SRC2 $O/R2.fastq.gz
  md5sum $SRC1 $O/R1.fastq.gz $SRC2 $O/R2.fastq.gz > $O/src.md5
  python3 - "$O/src.md5" <<'PYEOF' >> $O/timing.txt
import sys
lines=[l for l in open(sys.argv[1]).read().splitlines() if l.strip()]
hs=[l.split()[0] for l in lines]
ok=len(hs)>=4 and hs[0]==hs[1] and hs[2]==hs[3]
print("md5_pair_check=" + ("OK" if ok else "NG"))
PYEOF
  local IP=$(python3 -c "
import gzip
f=gzip.open('$O/R1.fastq.gz'); n=0
for i,l in enumerate(f):
    if i%4==0: n+=1
print(n)
")
  echo "input_pairs=$IP" >> $O/timing.txt
  # --- megahit 実走 ---
  /usr/bin/megahit -1 $O/R1.fastq.gz -2 $O/R2.fastq.gz --presets meta-sensitive -t $THREADS --min-contig-len 200 -o $O/mega_out > $O/megahit.log 2>&1
  local RC=$?
  local SEC=$(( $(date +%s) - T0 ))
  echo "megahit rc=$RC sec=$SEC" >> $O/timing.txt
  # --- contig 抽出＋メトリクス ---
  local CONT=$O/${ARM_ID}_contigs.fasta
  if [ $RC = 0 ] && [ -s $O/mega_out/final.contigs.fa ]; then
    cp $O/mega_out/final.contigs.fa $CONT
  fi
  python3 - "$S" "$ARM" "$O" "$BASE" "$RC" "$IP" "$SEC" <<'PYEOF' >> $O/timing.txt
import sys, os
S,ARM,O,BASE,RC,IP,SEC=sys.argv[1:8]
RC=int(RC); IP=int(IP); SEC=int(SEC)
cont=os.path.join(O,f"{S}_{ARM}_contigs.fasta")
seqs=[]; s=""
if os.path.exists(cont):
    for ln in open(cont):
        if ln.startswith(">"):
            if s: seqs.append(len(s)); s=""
        else: s+=ln.strip()
    if s: seqs.append(len(s))
seqs.sort(reverse=True)
n=len(seqs); mx=seqs[0] if seqs else 0; total=sum(seqs); mean=(total//n) if n else 0
half=sum(seqs)//2; c=0; N50=0
for L in seqs:
    c+=L
    if c>=half: N50=L; break
line=f"{S}\t{ARM}\t{RC}\t{IP}\t{n}\t{N50}\t{mx}\t{mean}\t{total}\t{SEC}"
open(os.path.join(BASE,"mega_metrics.tsv"),"a").write(line+"\n")
print(line)
PYEOF
  log "DONE $S $ARM rc=$RC sec=$SEC"
  # --- 中間ファイル削除（root 空き対策・contigs/metrics/timing/src.md5 は保持）---
  rm -rf $O/mega_out $O/R1.fastq.gz $O/R2.fastq.gz
}

# --- md5 ベースライン（実行前）---
for f in work/ext10/runs/*/*_contigs.fasta work/ext11/*.py work/ext11/*.tsv work/ext6/out/*.fastq.gz; do md5sum $f 2>/dev/null; done | sort > $BASE/md5_baseline_before_mega.txt

cat $ORDER_FILE | while read line; do
  [ -z "$line" ] && continue
  S=${line%%:*}; ARM=${line##*:}
  run_one $S $ARM
done
echo "ALL MEGA RUNS DONE"
# --- md5 ベースライン（実行後）＋ 一致確認 ---
for f in work/ext10/runs/*/*_contigs.fasta work/ext11/*.py work/ext11/*.tsv work/ext6/out/*.fastq.gz; do md5sum $f 2>/dev/null; done | sort > $BASE/md5_baseline_after_mega.txt
diff $BASE/md5_baseline_before_mega.txt $BASE/md5_baseline_after_mega.txt > $BASE/md5_diff_mega.txt
if [ -s $BASE/md5_diff_mega.txt ]; then
  echo "MD5_BASELINE_MISMATCH see $BASE/md5_diff_mega.txt"; cat $BASE/md5_diff_mega.txt | head -20
else
  echo "MD5_BASELINE_IDENTICAL (117 files)"
fi
wc -l $BASE/md5_baseline_after_mega.txt
exit 0
