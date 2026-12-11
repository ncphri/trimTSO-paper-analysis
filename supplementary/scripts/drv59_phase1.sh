#!/bin/bash
# drv59_phase1.sh — ext59 Phase1: ベースライン pre → trimTSO 検証 → fastp ×16 → trimTSO trim ×16
# 書き込み = work/ext59/ のみ。既存領域（raw fastq・adapters）は読み取りのみ。
set -u
W=work/ext59
LOG=$W/logs/phase1.log
T=$W/times_phase1.tsv
[ -s "$T" ] || printf 'step\tsample\tsec\trc\n' > $T
log(){ echo "[$(date '+%F %T')] $*" >> $LOG; }
timed(){ local tag=$1 s=$2; shift 2; local t0=$(date +%s); "$@" >> $LOG 2>&1; local rc=$?; local t1=$(date +%s)
  echo -e "$tag\t$s\t$((t1-t0))\t$rc" >> $T; log "$tag $s rc=$rc sec=$((t1-t0))"; [ $rc -ne 0 ] && return 1; return 0; }

# ── 0. baseline pre ──
D23=/home/ngsuser/Documents/230327Fastq; D14=/home/ngsuser/Documents/261014Fastq; D29=/home/ngsuser/Documents/261029Fastq
cat > $W/baseline.list <<EOF
$D23/20220010_S2_L001_R1_001.fastq.gz
$D23/20220010_S2_L001_R2_001.fastq.gz
$D23/20220011_S3_L001_R1_001.fastq.gz
$D23/20220011_S3_L001_R2_001.fastq.gz
$D23/20220012_S4_L001_R1_001.fastq.gz
$D23/20220012_S4_L001_R2_001.fastq.gz
$D14/NC_S96_L001_R1_001.fastq.gz
$D14/NC_S96_L001_R2_001.fastq.gz
$D14/S20260175-T_S1_L001_R1_001.fastq.gz
$D14/S20260175-T_S1_L001_R2_001.fastq.gz
$D14/S20260176-F_S2_L001_R1_001.fastq.gz
$D14/S20260176-F_S2_L001_R2_001.fastq.gz
$D29/S20260277-N_S1_L001_R1_001.fastq.gz
$D29/S20260277-N_S1_L001_R2_001.fastq.gz
$D29/S20260283-T_S7_L001_R1_001.fastq.gz
$D29/S20260283-T_S7_L001_R2_001.fastq.gz
$D29/S20260289-C_S13_L001_R1_001.fastq.gz
$D29/S20260289-C_S13_L001_R2_001.fastq.gz
$D29/S20260313-T_S37_L001_R1_001.fastq.gz
$D29/S20260313-T_S37_L001_R2_001.fastq.gz
$D29/S20260307-N_S31_L001_R1_001.fastq.gz
$D29/S20260307-N_S31_L001_R2_001.fastq.gz
$D29/S20260308-N_S32_L001_R1_001.fastq.gz
$D29/S20260308-N_S32_L001_R2_001.fastq.gz
$D29/S20260321-N_S45_L001_R1_001.fastq.gz
$D29/S20260321-N_S45_L001_R2_001.fastq.gz
$D29/S20260320-T_S44_L001_R1_001.fastq.gz
$D29/S20260320-T_S44_L001_R2_001.fastq.gz
$D29/S20260318-T_S42_L001_R1_001.fastq.gz
$D29/S20260318-T_S42_L001_R2_001.fastq.gz
$D29/S20260299-U_S23_L001_R1_001.fastq.gz
$D29/S20260299-U_S23_L001_R2_001.fastq.gz
$D29/analysis/adapters/PaFuM2_adapters_noTSO.fa
EOF
md5sum $(cat $W/baseline.list) > $W/baseline_pre.md5 2>>$LOG && log "BASELINE_PRE rc=0 n=$(wc -l < $W/baseline_pre.md5)" || { log BASELINE_PRE_FAIL; exit 1; }
# fa md5 gate
[ "$(md5sum $W/bin/TSO2H2.fa | cut -d' ' -f1)" = "6a62d40cc5965e429d09807f73bd457f" ] || { log FA_MD5_FAIL; exit 1; }
log "FA md5 OK"

# ── 1. trimTSO バイナリ（公開ビルド・md5 34bcde74d93734afc24bb7bfe168e63b 検証）──
[ "$(md5sum $W/bin/trimTSO | cut -d' ' -f1)" = "34bcde74d93734afc24bb7bfe168e63b" ] || { log BIN_MD5_FAIL; exit 1; }

# ── 2. fastp + trimTSO trim（16 ライブラリー）──
LIBS="20220010_S2 20220011_S3 20220012_S4 NC_S96 S20260175-T_S1 S20260176-F_S2 S20260277-N_S1 S20260283-T_S7 S20260289-C_S13 S20260313-T_S37 S20260307-N_S31 S20260308-N_S32 S20260321-N_S45 S20260320-T_S44 S20260318-T_S42 S20260299-U_S23"
rawdir(){ case "$1" in 2022001*) echo $D23;; NC_S96|S20260175-T_S1|S20260176-F_S2) echo $D14;; *) echo $D29;; esac; }
ADAP=$D29/analysis/adapters/PaFuM2_adapters_noTSO.fa
PB=$W/bin/trimTSO
FAH2=$W/bin/TSO2H2.fa
for S in $LIBS; do
  RD=$(rawdir $S)
  R1=$RD/${S}_L001_R1_001.fastq.gz; R2=$RD/${S}_L001_R2_001.fastq.gz
  [ -s $R1 ] && [ -s $R2 ] || { log "RAW_MISSING $S"; exit 1; }
  F1=$W/in/${S}_fp_R1.fastq.gz; F2=$W/in/${S}_fp_R2.fastq.gz
  if [ ! -s $F1 ]; then
    timed fastp $S /usr/local/bin/fastp -i $R1 -I $R2 -o $F1 -O $F2 --thread 6 \
      --low_complexity_filter --adapter_fasta $ADAP -5 -3 -M 30 -q 30 -u 25 \
      --length_required 50 --trim_poly_g -h $W/in/${S}_fastp.html -j $W/in/${S}_fastp.json || exit 1
  else log "FASTP_SKIP $S"; fi
  O1=$W/out_real/${S}_trimTSO_R1.fastq.gz; O2=$W/out_real/${S}_trimTSO_R2.fastq.gz; TS=$W/out_real/${S}_trimTSO_ts.fastq.gz
  if [ ! -s $O1 ]; then
    timed trim_P $S $PB -i $F1 -I $F2 -o $W/work/t1 -O $W/work/t2 -s $W/work/ts -f $FAH2 -l 0 -r -p -t 4 || exit 1
    gzip -f $W/work/t1.fastq $W/work/t2.fastq $W/work/ts.fastq || exit 1
    mv -f $W/work/t1.fastq.gz $O1; mv -f $W/work/t2.fastq.gz $O2; mv -f $W/work/ts.fastq.gz $TS
    log "TRIM_MOVED $S"
  else log "TRIM_SKIP $S"; fi
done
echo PHASE1_DONE >> $LOG
