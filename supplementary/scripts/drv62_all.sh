#!/bin/bash
# drv62_all.sh — ext62: 残存断片の SMART-9N 由来確認（①陰性対照 ②偶然一致率 ③座位分布 ＋ 構造）
# 書込み = work/ext62/ のみ。既存領域（raw fastq・work/ext59・hg38）は読み取りのみ。
set -u
W=work/ext62
LOG=$W/logs/all.log
T=$W/times62.tsv
[ -s "$T" ] || printf 'step\tlabel\tsec\trc\n' > $T
mkdir -p $W/out/fa
log(){ echo "[$(date '+%F %T')] $*" >> $LOG; }
timed(){ local tag=$1 s=$2; shift 2; local t0=$(date +%s); "$@" >> $LOG 2>&1; local rc=$?; local t1=$(date +%s)
  echo -e "$tag\t$s\t$((t1-t0))\t$rc" >> $T; log "$tag $s rc=$rc sec=$((t1-t0))"; [ $rc -ne 0 ] && return 1; return 0; }

D23=/home/ngsuser/Documents/230327Fastq; D14=/home/ngsuser/Documents/261014Fastq; D29=/home/ngsuser/Documents/261029Fastq
ADAP=$D29/analysis/adapters/PaFuM2_adapters_noTSO.fa
REF=/home/ngsuser/reference/hg38.fa
W59=work/ext59
NEG3="20220010_S2 20220011_S3 20220012_S4"
NC=NC_S96
REAL12="S20260175-T_S1 S20260176-F_S2 S20260277-N_S1 S20260283-T_S7 S20260289-C_S13 S20260313-T_S37 S20260307-N_S31 S20260308-N_S32 S20260321-N_S45 S20260320-T_S44 S20260318-T_S42 S20260299-U_S23"
S16="$NEG3 $NC $REAL12"
EXT13="20220003_S1 20220013_S5 20220014_S6 20220016_S7 20220017_S8 20220018_S9 20220019_S10 20220024_S11 20220025_S12 20220026_S13 20220031_S14 20220032_S15 20220036_S16"
rawdir(){ case "$1" in 2022*) echo $D23;; NC_S96|S20260175-T_S1|S20260176-F_S2) echo $D14;; *) echo $D29;; esac; }

# ══ A1. baseline pre ══
{ for S in $S16; do RD=$(rawdir $S); echo $RD/${S}_L001_R1_001.fastq.gz; echo $RD/${S}_L001_R2_001.fastq.gz; done
  for S in $EXT13; do [ -s $D23/${S}_L001_R1_001.fastq.gz ] && { echo $D23/${S}_L001_R1_001.fastq.gz; echo $D23/${S}_L001_R2_001.fastq.gz; }
  done
  [ -s $D23/Undetermined_S0_L001_R1_001.fastq.gz ] && { echo $D23/Undetermined_S0_L001_R1_001.fastq.gz; echo $D23/Undetermined_S0_L001_R2_001.fastq.gz; }
  for S in $S16; do echo $W59/in/${S}_fp_R1.fastq.gz; echo $W59/in/${S}_fp_R2.fastq.gz; done
  echo $W59/out/posclass59.tsv; echo $W59/baseline_pre.md5; echo $ADAP; echo $REF; } > $W/baseline_list.txt
timed baseline_pre NA md5sum $(cat $W/baseline_list.txt)
log "BASELINE_PRE n=$(wc -l < $W/baseline_pre.md5)"

# ══ A2. raw md5 ゲート（59 記録値 == 現値・ビット一致）══
: > $W/out/raw_gate59_62.tsv
while read -r m f; do cur=$(md5sum "$f" | cut -d' ' -f1)
  [ "$m" = "$cur" ] && echo -e "$f\tMATCH" >> $W/out/raw_gate59_62.tsv || echo -e "$f\tMISMATCH\trec=$m\tcur=$cur" >> $W/out/raw_gate59_62.tsv
done < $W59/baseline_pre.md5
log "RAW_GATE match=$(grep -c MATCH $W/out/raw_gate59_62.tsv) mismatch=$(grep -c MISMATCH $W/out/raw_gate59_62.tsv)"

# ══ A3. fastp 再走（59 と同一 recipe・16 ライブラリー）→ 62 in/ → 59 出力と md5 一致検証 ══
for S in $S16; do
  RD=$(rawdir $S); R1=$RD/${S}_L001_R1_001.fastq.gz; R2=$RD/${S}_L001_R2_001.fastq.gz
  [ -s $R1 ] && [ -s $R2 ] || { log "RAW_MISSING $S"; exit 1; }
  if [ ! -s $W/in/${S}_fp_R1.fastq.gz ]; then
    timed fastp $S /usr/local/bin/fastp -i $R1 -I $R2 -o $W/in/${S}_fp_R1.fastq.gz -O $W/in/${S}_fp_R2.fastq.gz \
      --thread 6 --low_complexity_filter --adapter_fasta $ADAP -5 -3 -M 30 -q 30 -u 25 \
      --length_required 50 --trim_poly_g -h $W/in/${S}_fastp.html -j $W/in/${S}_fastp.json || exit 1
  fi
  a=$(md5sum $W/in/${S}_fp_R1.fastq.gz | cut -d' ' -f1); b=$(md5sum $W59/in/${S}_fp_R1.fastq.gz | cut -d' ' -f1)
  c=$(md5sum $W/in/${S}_fp_R2.fastq.gz | cut -d' ' -f1); d=$(md5sum $W59/in/${S}_fp_R2.fastq.gz | cut -d' ' -f1)
  if [ "$a" = "$b" ] && [ "$c" = "$d" ]; then echo -e "$S\tEQ" >> $W/out/fp_bitmatch59.tsv
  else echo -e "$S\tNEQ\t62R1=$a\t59R1=$b\t62R2=$c\t59R2=$d" >> $W/out/fp_bitmatch59.tsv; fi
done
log "FP_BITMATCH eq=$(grep -c 'EQ$' $W/out/fp_bitmatch59.tsv) neq=$(grep -c NEQ $W/out/fp_bitmatch59.tsv)"

# ══ B1. posclass62 — ①陰性対照（fp 臂）＋ raw 臂（neg3・ext13・Undetermined）══
PC=$W/scripts/posclass62.py
OUTPC=$W/out/posclass62_counts.tsv
printf 'label\tarm\tmate\tntot\tnres\tat_5p\tnear5p_junk\tat_3p\tint_next_TSO\tint_adapter_prefix\tint_diverged_mid\tint_polyA\tint_other\tp5_full\tp5_suf\tp5_prediv\tp3_full\tp3_suf\tp3_pre\tp3_sufdiv\tf30\n' > $OUTPC
for S in $NEG3; do
  timed pc_neg3fp $S python3 $PC ${S}_fp none $W/in/${S}_fp_R1.fastq.gz $W/in/${S}_fp_R2.fastq.gz $OUTPC || exit 1
  RD=$(rawdir $S)
  timed pc_neg3raw $S python3 $PC ${S}_raw none $RD/${S}_L001_R1_001.fastq.gz $RD/${S}_L001_R2_001.fastq.gz $OUTPC || exit 1
done
for S in $EXT13; do
  [ -s $D23/${S}_L001_R1_001.fastq.gz ] || { log "EXT_MISSING $S"; continue; }
  timed pc_ext13raw $S python3 $PC ${S}_raw none $D23/${S}_L001_R1_001.fastq.gz $D23/${S}_L001_R2_001.fastq.gz $OUTPC || exit 1
done
if [ -s $D23/Undetermined_S0_L001_R1_001.fastq.gz ]; then
  timed pc_undetraw Undetermined_S0 python3 $PC Undetermined_S0_raw none $D23/Undetermined_S0_L001_R1_001.fastq.gz $D23/Undetermined_S0_L001_R2_001.fastq.gz $OUTPC || exit 1
fi

# ══ B2. 実データ fp（none 臂）再走 ＝ 59 とのクロスチェック ＋ シャンフル母集団 ══
for S in $NC $REAL12; do
  timed pc_realfp $S python3 $PC ${S}_fp none $W/in/${S}_fp_R1.fastq.gz $W/in/${S}_fp_R2.fastq.gz $OUTPC || exit 1
done
ARGS=""; for S in $REAL12; do ARGS="$ARGS $W/in/${S}_fp_R1.fastq.gz $W/in/${S}_fp_R2.fastq.gz"; done
timed shuffle62 REAL12 python3 $W/scripts/shuffle62.py $W/in/SHUF12_R1.fastq.gz $W/in/SHUF12_R2.fastq.gz 62 $ARGS || exit 1
timed pc_shuf SHUF12 python3 $PC SHUF12_none none $W/in/SHUF12_R1.fastq.gz $W/in/SHUF12_R2.fastq.gz $OUTPC || exit 1

# ══ B3. 59 posclass59.tsv と none 臂クロスチェック ══
python3 - <<'EOF' >> $W/logs/all.log 2>&1
rec = {}
for l in open("work/ext59/out/posclass59.tsv"):
    p = l.rstrip("\n").split("\t")
    if p[1] == "none": rec[(p[0], p[2])] = p[3:]
bad = 0; tot = 0
with open("work/ext62/out/crosscheck59_62.tsv", "w") as fo:
    for l in open("work/ext62/out/posclass62_counts.tsv"):
        p = l.rstrip("\n").split("\t")
        if p[0] == "label" or not p[0].endswith("_fp"): continue
        k = (p[0][:-3], p[2]); tot += 1
        ok = rec.get(k) == p[3:]
        if not ok: bad += 1
        fo.write(f"{k[0]}\t{k[1]}\t{'MATCH' if ok else 'MISMATCH'}\n")
print(f"CROSSCHECK tot={tot} bad={bad}")
EOF

# ══ C. ③④ posseg62 → bwa hg38 → 座位統計 ══
ARGS=""; for S in $REAL12; do ARGS="$ARGS $S=$W/in/${S}_fp_R1.fastq.gz $S=$W/in/${S}_fp_R2.fastq.gz"; done
timed posseg62 REAL12 python3 $W/scripts/posseg62.py $W/out/seg62_all.tsv work $W/out/fa $ARGS || exit 1
cat $W/out/fa/seg62_*.fa > $W/work/allseg62.fa
timed bwa_hg38 REAL12 bash -c "bwa mem -t 8 $REF $W/work/allseg62.fa 2>> $W/logs/all.log | samtools sort -@4 -o $W/work/seg62.bam - && samtools index $W/work/seg62.bam" || exit 1
timed segstats62 NA python3 $W/scripts/segstats62.py $W/work/seg62.bam $W/out/fa $W/out/seg62_locus_stats.tsv $W/out/seg62_examples.txt || exit 1

# ══ D1. 構造統計（seg62_all.tsv）＋ 型別率表（fp 実データ vs シャッフル vs 陰性対照）══
python3 - <<'EOF' >> $W/logs/all.log 2>&1
import collections
# 構造: 型別 a0/a1/seg_len
h5 = collections.Counter(); h3 = collections.Counter(); segl = collections.defaultdict(list)
n = collections.Counter()
for l in open("work/ext62/out/seg62_all.tsv"):
    lib, mate, idx, typ, ts, te, a0, a1, L, sl = l.rstrip().split("\t")
    n[typ] += 1; segl[typ].append(int(sl))
    (h5 if typ.startswith("p5") else h3)[(typ, int(a0), int(a1))] += 1
with open("work/ext62/out/struct62_types.tsv", "w") as fo:
    fo.write("type\tn\tseg_mean\tseg_ge30_frac\ttop_a0a1\n")
    for t in sorted(n):
        s = segl[t]; ge30 = sum(1 for x in s if x >= 30) / len(s)
        top = sorted(((c, (a0, a1)) for (tt, a0, a1), c in ((h5 if t.startswith("p5") else h3).items()) if tt == t), reverse=True)[:5]
        fo.write(f"{t}\t{n[t]}\t{sum(s)/len(s):.1f}\t{ge30:.4f}\t" + ";".join(f"a0={a0},a1={a1}:{c}" for c, (a0, a1) in top) + "\n")
# 型別率表
COLS = ["p5_full","p5_suf","p5_prediv","p3_full","p3_suf","p3_pre","p3_sufdiv"]
def agg(pred):
    tot = 0; cnt = collections.Counter()
    for l in open("work/ext62/out/posclass62_counts.tsv"):
        p = l.rstrip("\n").split("\t")
        if p[0] == "label" or not pred(p[0]): continue
        tot += int(p[3])
        for j, c in enumerate(COLS): cnt[c] += int(p[13 + j])
    return tot, cnt
neg3 = {"20220010_S2_raw", "20220011_S3_raw", "20220012_S4_raw"}
groups = {
 "REAL12_fp_none": lambda x: x.endswith("_fp") and not x.startswith("NC_S96"),
 "SHUF12_shuffled": lambda x: x == "SHUF12_none",
 "NEG3_fp_none": lambda x: x in ("20220010_S2_fp","20220011_S3_fp","20220012_S4_fp"),
 "NEG3_raw_none": lambda x: x in neg3,
 "EXT13_raw_none": lambda x: x.endswith("_raw") and x not in neg3,
}
with open("work/ext62/out/types62_chance_table.tsv", "w") as fo:
    fo.write("group\tntot\t" + "\t".join(f"{c}_n\t{c}_perM" for c in COLS) + "\n")
    for g, pr in groups.items():
        tot, cnt = agg(pr)
        fo.write(g + "\t" + str(tot) + "\t" + "\t".join(f"{cnt[c]}\t{1e6*cnt[c]/tot:.2f}" for c in COLS) + "\n")
print("TABLES62_DONE")
EOF

# ══ D2. baseline post ══
timed baseline_post NA md5sum $(cat $W/baseline_list.txt)
diff $W/baseline_pre.md5 $W/baseline_post.md5 > $W/out/baseline_diff.txt && echo "BASELINE_IDENTICAL" >> $W/logs/all.log || echo "BASELINE_DIFF!!" >> $W/logs/all.log
log "ALL_DONE"
