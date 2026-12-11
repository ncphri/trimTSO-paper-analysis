#!/bin/bash
# k2fix66.sh — kraken2 再走（初回: k2_66/ ディレクトリ未作成で --output/--report が書けなかったため。
#   分類自体は完走・stderr サマリは score.log に記録済みだが、成果物（per-read 出力・report）再生成のため再走。
#   読み取り: work/ext66/out 書き込み: work/ext66/ のみ）
set -u
W=work/ext66
mkdir -p $W/k2_66
LOG=$W/logs/k2fix.log
T=$W/times_k2fix.tsv
[ -s $T ] || printf 'sample\tarm\tsec\trc\n' > $T
log(){ echo "[$(date '+%F %T')] $*" >> $LOG; }
set +u
source /home/ngsuser/miniforge3/etc/profile.d/conda.sh
conda activate metagenome_virus-assembly
set -u
DB=/home/ngsuser/DB/kraken2-db/k2_pluspf_20260226
LIBS="20220010_S2 20220011_S3 20220012_S4 NC_S96 S20260175-T_S1 S20260176-F_S2 S20260277-N_S1 S20260283-T_S7 S20260289-C_S13 S20260299-U_S23 S20260307-N_S31 S20260308-N_S32 S20260313-T_S37 S20260318-T_S42 S20260320-T_S44 S20260321-N_S45"
for S in $LIBS; do
  for ARM in trimTSO x10; do
    R1=$W/out/${S}_${ARM}_R1.fastq.gz; R2=$W/out/${S}_${ARM}_R2.fastq.gz
    t0=$(date +%s)
    kraken2 --db $DB --paired --confidence 0.05 --threads 4 --memory-mapping \
      $R1 $R2 --output $W/k2_66/${S}.${ARM}.kraken_out.txt --report $W/k2_66/${S}.${ARM}.report.txt \
      > $W/logs/k2fix_${S}_${ARM}.log 2>&1
    rc=$?; t1=$(date +%s)
    echo -e "$S\t$ARM\t$((t1-t0))\t$rc" >> $T
    log "K2 $S $ARM rc=$rc sec=$((t1-t0))"
  done
done
# classified%（k2parse40 verbatim ロジック: C行/全行）
python3 - <<'EOF' > $W/out/k2_classified66.tsv
import glob, os
for f in sorted(glob.glob('work/ext66/k2_66/*.kraken_out.txt')):
    base = os.path.basename(f)[:-len('.kraken_out.txt')]
    S, ARM = base.rsplit('.', 1)
    total = classified = 0
    with open(f) as fh:
        for line in fh:
            total += 1
            if line.startswith('C\t'): classified += 1
    pct = 100.0*classified/total if total else 0.0
    print(f"{S}\t{ARM}\ttotal={total}\tclassified={classified}\tpct={pct:.4f}")
EOF
log "K2FIX_DONE classified_lines=$(wc -l < $W/out/k2_classified66.tsv)"
echo K2FIX_DONE
