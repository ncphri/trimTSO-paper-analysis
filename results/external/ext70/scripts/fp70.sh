
set -u
cd work/ext70
LOG=logs/run70.log; T=times_run70.tsv
[ -s $T ] || printf 'step\tsample\tsec\trc\n' > $T
log(){ echo "[$(date '+%F %T')] $*" >> $LOG; }
timed(){ local tag=$1 s=$2; shift 2; local t0=$(date +%s); "$@" >> $LOG 2>&1; local rc=$?; local t1=$(date +%s)
  echo -e "$tag\t$s\t$((t1-t0))\t$rc" >> $T; log "$tag $s rc=$rc sec=$((t1-t0))"; [ $rc -ne 0 ] && return 1; return 0; }
ADAP=/home/ngsuser/Documents/261029Fastq/analysis/adapters/PaFuM2_adapters_noTSO.fa
fpp(){ local S=$1 R1=$2 R2=$3
  [ -s fp_in/${S}_fp_R1.fastq.gz ] && { log "FASTP_SKIP $S"; return 0; }
  timed fastp $S /usr/local/bin/fastp -i $R1 -I $R2 -o fp_in/${S}_fp_R1.fastq.gz -O fp_in/${S}_fp_R2.fastq.gz \
    --thread 6 --low_complexity_filter --adapter_fasta $ADAP -5 -3 -M 30 -q 30 -u 25 \
    --length_required 50 --trim_poly_g -h fp_in/${S}_fastp.html -j fp_in/${S}_fastp.json; }
fps(){ local S=$1 R1=$2
  [ -s fp_in/${S}_fp_R1.fastq.gz ] && { log "FASTP_SKIP $S"; return 0; }
  timed fastp $S /usr/local/bin/fastp -i $R1 -o fp_in/${S}_fp_R1.fastq.gz \
    --thread 6 --low_complexity_filter --adapter_fasta $ADAP -5 -3 -M 30 -q 30 -u 25 \
    --length_required 50 --trim_poly_g -h fp_in/${S}_fastp.html -j fp_in/${S}_fastp.json; }
log PHASE_B_START
fpp EXT_HCM31 raw/SRR41469199_1.fastq raw/SRR41469199_2.fastq &
fpp EXT_HCM107 raw/SRR41469200_1.fastq raw/SRR41469200_2.fastq &
fpp EXT_HCM11 raw/SRR41469201_1.fastq raw/SRR41469201_2.fastq &
fpp CTRL_100sI raw/SRR40853911_1.fastq raw/SRR40853911_2.fastq &
fpp CTRL_13sI raw/SRR40863185_1.fastq raw/SRR40863185_2.fastq &
fps EXT_RVA100s raw/SRR40853910.fastq &
fps EXT_RVA13s raw/SRR40863182.fastq &
wait
log PHASE_B_DONE
echo FASTP_ALL_DONE >> logs/run70.log
