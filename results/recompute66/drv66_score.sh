#!/bin/bash
# drv66_score.sh — ext66 採点: run_eb1129.py verbatim（res13・zero・lost）＋ posclass62.py verbatim
#   ＋ kraken2 本番 recipe（trimTSO・x10 アーム出力）＝ classified% ＋ 65 除去名とのペア単位整合照合
# 書き込み = work/ext66/ のみ
set -u
W=work/ext66
S65=work/ext65
LOG=$W/logs/score.log
T=$W/times_score.tsv
[ -s $T ] || printf 'sample\tstep\tsec\trc\n' > $T
log(){ echo "[$(date '+%F %T')] $*" >> $LOG; }
run(){ local tag=$1 s=$2; shift 2; local t0=$(date +%s); "$@" >> $LOG 2>&1; local rc=$?; local t1=$(date +%s)
       echo -e "$s\t$tag\t$((t1-t0))\t$rc" >> $T
       log "$tag $s rc=$rc sec=$((t1-t0))"
       return $rc; }

EB=$W/scripts/run_eb1129.py
POS=$W/scripts/posclass62.py
LIBS="20220010_S2 20220011_S3 20220012_S4 NC_S96 S20260175-T_S1 S20260176-F_S2 S20260277-N_S1 S20260283-T_S7 S20260289-C_S13 S20260299-U_S23 S20260307-N_S31 S20260308-N_S32 S20260313-T_S37 S20260318-T_S42 S20260320-T_S44 S20260321-N_S45"

# ── 0. 65 除去名 × 66 入力(pub) ペア単位整合（除去名が pub に 0 件であること）──
: > $W/out/names_consistency66.tsv
for S in $LIBS; do
  python3 - $S $S65 $W <<'EOF' > $W/out/names_consistency66_${S}.tsv
import gzip, sys
S, S65, W = sys.argv[1], sys.argv[2], sys.argv[3]
removed = set()
for line in open(f"{S65}/ht2/{S}.mapped_names"):
    r = line.strip().split("\t")[0]
    if r and not r.startswith("@"): removed.add(r)
for line in open(f"{S65}/k2/{S}.euk_names.txt"):
    r = line.strip()
    if r: removed.add(r)
n_pub = 0; overlap = 0
with gzip.open(f"{W}/in/{S}_R1.pub.fastq.gz", "rt") as f:
    while True:
        h = f.readline()
        if not h: break
        f.readline(); f.readline(); f.readline()
        q = h[1:].split()[0]
        n_pub += 1
        if q in removed: overlap += 1
print(f"{S}\tpub_pairs={n_pub}\tremoved_names={len(removed)}\tpub_overlap={overlap}")
EOF
  log "names_check $S rc=$?"
done
cat $W/out/names_consistency66_*.tsv > $W/out/names_consistency66.tsv

# ── 1. run_eb1129（res13・zero・lost）──
for S in $LIBS; do
  run eb_$S $S python3 $EB $S \
    none:$W/fp_in/${S}_fp_R1.fastq.gz:$W/fp_in/${S}_fp_R2.fastq.gz \
    trimTSO:$W/out/${S}_trimTSO_R1.fastq.gz:$W/out/${S}_trimTSO_R2.fastq.gz \
    redacted:$W/out/${S}_redacted_R1.fastq.gz:$W/out/${S}_redacted_R2.fastq.gz \
    x10:$W/out/${S}_x10_R1.fastq.gz:$W/out/${S}_x10_R2.fastq.gz \
    > $W/score/eb1129_${S}.tsv
  log "EB $S rc=$?"
done

# ── 2. posclass62（型別・terminal 残存）──
: > $W/out/posclass/posclass66.tsv
for S in $LIBS; do
  for ARM in none trimTSO redacted x10; do
    case $ARM in none) R1=$W/fp_in/${S}_fp_R1.fastq.gz; R2=$W/fp_in/${S}_fp_R2.fastq.gz;;
                 *) R1=$W/out/${S}_${ARM}_R1.fastq.gz; R2=$W/out/${S}_${ARM}_R2.fastq.gz;; esac
    run pos_${ARM} $S python3 $POS $S $ARM $R1 $R2 $W/out/posclass/posclass66.tsv
  done
done

# ── 3. kraken2（本番 recipe verbatim・trimTSO・x10 アーム）──
set +u
source /home/ngsuser/miniforge3/etc/profile.d/conda.sh
conda activate metagenome_virus-assembly
set -u
DB=/home/ngsuser/DB/kraken2-db/k2_pluspf_20260226
for S in $LIBS; do
  for ARM in trimTSO x10; do
    R1=$W/out/${S}_${ARM}_R1.fastq.gz; R2=$W/out/${S}_${ARM}_R2.fastq.gz
    if [ ! -s $W/k2_66/${S}.${ARM}.kraken_out.txt ]; then
      run k2_${ARM} $S kraken2 --db $DB --paired --confidence 0.05 --threads 4 --memory-mapping \
        $R1 $R2 --output $W/k2_66/${S}.${ARM}.kraken_out.txt --report $W/k2_66/${S}.${ARM}.report.txt \
        > $W/logs/k2_${S}_${ARM}.log 2>&1
      log "K2 $S $ARM rc=$?"
    else log "K2_SKIP $S $ARM"; fi
  done
done
# classified% 集計（k2parse40 verbatim ロジック: C行/全行）
python3 - <<'EOF' > work/ext66/out/k2_classified66.tsv
import glob, os, re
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
log SCORE66_DONE
echo SCORE66_DONE
