#!/bin/bash
# drv62_resume.sh — ext62 再開（20220026_S13_R1 がディスク上で gzip 途中で切れていたため posclass rc=1 → 停止）
#   ・20220026_S13 は zcat 部分解凍 → 平文リーダー variant で続行（正直記録）
#   ・baseline_pre.md5 は drv62_all の timed バグで all.log に出た → ここから復元
# 書込み = work/ext62/ のみ。
set -u
W=work/ext62
LOG=$W/logs/resume.log
T=$W/times62.tsv
[ -s "$T" ] || printf 'step\tlabel\tsec\trc\n' > $T
log(){ echo "[$(date '+%F %T')] $*" >> $LOG; }
timed(){ local tag=$1 s=$2; shift 2; local t0=$(date +%s); "$@" >> $LOG 2>&1; local rc=$?; local t1=$(date +%s)
  echo -e "$tag\t$s\t$((t1-t0))\t$rc" >> $T; log "$tag $s rc=$rc sec=$((t1-t0))"; [ $rc -ne 0 ] && return 1; return 0; }
D23=/home/ngsuser/Documents/230327Fastq
REF=/home/ngsuser/reference/hg38.fa
NEG3="20220010_S2 20220011_S3 20220012_S4"
NC=NC_S96
REAL12="S20260175-T_S1 S20260176-F_S2 S20260277-N_S1 S20260283-T_S7 S20260289-C_S13 S20260313-T_S37 S20260307-N_S31 S20260308-N_S32 S20260321-N_S45 S20260320-T_S44 S20260318-T_S42 S20260299-U_S23"
PC=$W/scripts/posclass62.py
OUTPC=$W/out/posclass62_counts.tsv

# ══ 0. baseline_pre 復元（all.log の pre ブロック＝リスト先頭 N 行）＋ 26_S13 部分解凍 ══
N=$(wc -l < $W/baseline_list.txt)
grep -E '^[0-9a-f]{32}  /' $W/logs/all.log | head -$N > $W/baseline_pre.md5
log "BASELINE_PRE_RECOVERED n=$(wc -l < $W/baseline_pre.md5) list=$N"
cp $PC $W/scripts/posclass62u.py
sed -i 's/gzip\.open(path, "rt")/open(path, "rt")/' $W/scripts/posclass62u.py
printf 'sample\tstatus\n' > $W/out/ext13_trunc_note.tsv
if [ ! -s $W/work/20220026_S13_R1.fq ]; then
  zcat $D23/20220026_S13_L001_R1_001.fastq.gz > $W/work/20220026_S13_R1.fq; rc1=$?
  zcat $D23/20220026_S13_L001_R2_001.fastq.gz > $W/work/20220026_S13_R2.fq; rc2=$?
  echo -e "20220026_S13\tR1_zcat_rc=${rc1}_R2_zcat_rc=${rc2} (R1 gzip truncated on disk, partial reads classified)" >> $W/out/ext13_trunc_note.tsv
  log "ZCAT_26S13 rc1=$rc1 rc2=$rc2 (R1 truncated on disk)"
fi
grep -q '20220026_S13_raw' $OUTPC || timed pc_ext13raw_part 20220026_S13 python3 $W/scripts/posclass62u.py 20220026_S13_raw_none_truncated none $W/work/20220026_S13_R1.fq $W/work/20220026_S13_R2.fq $OUTPC || exit 1

# ══ 1. 残 ext13 ＋ Undetermined ══
for S in 20220031_S14 20220032_S15 20220036_S16; do
  grep -q "${S}_raw" $OUTPC || timed pc_ext13raw $S python3 $PC ${S}_raw none $D23/${S}_L001_R1_001.fastq.gz $D23/${S}_L001_R2_001.fastq.gz $OUTPC || exit 1
done
if [ -s $D23/Undetermined_S0_L001_R1_001.fastq.gz ]; then
  grep -q "Undetermined_S0_raw" $OUTPC || timed pc_undetraw Undetermined_S0 python3 $PC Undetermined_S0_raw none $D23/Undetermined_S0_L001_R1_001.fastq.gz $D23/Undetermined_S0_L001_R2_001.fastq.gz $OUTPC || exit 1
fi

# ══ 2. 実データ fp none 臂（59 クロスチェック用）＋ シャンフル ══
for S in $NC $REAL12; do
  grep -q "${S}_fp" $OUTPC || timed pc_realfp $S python3 $PC ${S}_fp none $W/in/${S}_fp_R1.fastq.gz $W/in/${S}_fp_R2.fastq.gz $OUTPC || exit 1
done
if [ ! -s $W/in/SHUF12_R1.fastq.gz ]; then
  ARGS=""; for S in $REAL12; do ARGS="$ARGS $W/in/${S}_fp_R1.fastq.gz $W/in/${S}_fp_R2.fastq.gz"; done
  timed shuffle62 REAL12 python3 $W/scripts/shuffle62.py $W/in/SHUF12_R1.fastq.gz $W/in/SHUF12_R2.fastq.gz 62 $ARGS || exit 1
fi
grep -q "SHUF12_none" $OUTPC || timed pc_shuf SHUF12 python3 $PC SHUF12_none none $W/in/SHUF12_R1.fastq.gz $W/in/SHUF12_R2.fastq.gz $OUTPC || exit 1

# ══ 3. 59 クロスチェック ══
python3 - <<'EOF' >> $W/logs/resume.log 2>&1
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

# ══ 4. ③④ posseg → bwa hg38 → 座位統計 ══
if [ ! -s $W/out/seg62_all.tsv ]; then
  ARGS=""; for S in $REAL12; do ARGS="$ARGS $S=$W/in/${S}_fp_R1.fastq.gz $S=$W/in/${S}_fp_R2.fastq.gz"; done
  timed posseg62 REAL12 python3 $W/scripts/posseg62.py $W/out/seg62_all.tsv work $W/out/fa $ARGS || exit 1
fi
cat $W/out/fa/seg62_*.fa > $W/work/allseg62.fa
if [ ! -s $W/work/seg62.bam ]; then
  timed bwa_hg38 REAL12 bash -c "bwa mem -t 8 $REF $W/work/allseg62.fa 2>> $W/logs/resume.log | samtools sort -@4 -o $W/work/seg62.bam - && samtools index $W/work/seg62.bam" || exit 1
fi
timed segstats62 NA python3 $W/scripts/segstats62.py $W/work/seg62.bam $W/out/fa $W/out/seg62_locus_stats.tsv $W/out/seg62_examples.txt || exit 1

# ══ 5. 構造統計 ＋ 偶然一致率表 ══
python3 - <<'EOF' >> $W/logs/resume.log 2>&1
import collections
h5 = collections.Counter(); h3 = collections.Counter(); segl = collections.defaultdict(list); n = collections.Counter()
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
def is_raw(x): return x.endswith("_raw") or x.endswith("_raw_none_truncated")
groups = {
 "REAL12_fp_none": lambda x: x.endswith("_fp") and not x.startswith("NC_S96"),
 "NC_S96_fp_none": lambda x: x == "NC_S96_fp",
 "SHUF12_shuffled": lambda x: x == "SHUF12_none",
 "NEG3_fp_none": lambda x: x in ("20220010_S2_fp","20220011_S3_fp","20220012_S4_fp"),
 "NEG3_raw_none": lambda x: x in neg3,
 "EXT13_26S13_trunc": lambda x: x == "20220026_S13_raw_none_truncated",
 "EXT13_raw_none": lambda x: is_raw(x) and x not in neg3 and x != "20220026_S13_raw_none_truncated",
}
with open("work/ext62/out/types62_chance_table.tsv", "w") as fo:
    fo.write("group\tntot\t" + "\t".join(f"{c}_n\t{c}_perM" for c in COLS) + "\n")
    for g, pr in groups.items():
        tot, cnt = agg(pr)
        fo.write(g + "\t" + str(tot) + "\t" + "\t".join(f"{cnt[c]}\t{1e6*cnt[c]/max(tot,1):.2f}" for c in COLS) + "\n")
print("TABLES62_DONE")
EOF

# ══ 6. baseline post（正しいリダイレクト）＋ 比較 ══
md5sum $(cat $W/baseline_list.txt) > $W/baseline_post.md5 2>> $W/logs/resume.log; log "BASELINE_POST rc=$? n=$(wc -l < $W/baseline_post.md5)"
sort $W/baseline_pre.md5 > $W/work/pre.s; sort $W/baseline_post.md5 > $W/work/post.s
diff $W/work/pre.s $W/work/post.s > $W/out/baseline_diff.txt && log "BASELINE_IDENTICAL" || log "BASELINE_DIFF!!"
log "RESUME_ALL_DONE"
