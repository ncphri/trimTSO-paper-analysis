set -u
cd work/ext74
SRC=work/ext70
T=times_run74.tsv
[ -s $T ] || printf 'step\tsample\tsec\trc\n' > $T
log(){ echo "[$(date '+%F %T')] $*" >> logs/run74.log; }
timed(){ local tag=$1 s=$2; shift 2; local t0=$(date +%s); "$@" >> logs/run74.log 2>&1; local rc=$?; local t1=$(date +%s)
  echo -e "$tag\t$s\t$((t1-t0))\t$rc" >> $T; log "$tag $s rc=$rc sec=$((t1-t0))"; [ $rc -ne 0 ] && return 1; return 0; }
ADAP=/home/ngsuser/Documents/261029Fastq/analysis/adapters/PaFuM2_adapters_noTSO.fa
PB=$SRC/bin/trimTSO
FARLB=$SRC/fa/TSO2H2_paperRLB.fa
TSOF_RLB=GCTAATCATTGCTTTTTCGTGCGCCGCTTCAACATGGG
TSOR_RLB=CCCATGTTGAAGCGGCGCACGAAAAAGCAATGATTAGC
RT19=TTTTTCGTGCGCCGCTTCAAC
PCRR=GTTGAAGCGGCGCACGAAAAA
mkdir -p fp_in74 out74 score74
# 1) fastp（fp70.sh と同一パラメータ・単端）
fps(){ local S=$1
  timed fastp $S /usr/local/bin/fastp -i raw/$S.fastq -o fp_in74/${S}_fp_R1.fastq.gz \
    --thread 4 --low_complexity_filter --adapter_fasta $ADAP -5 -3 -M 30 -q 30 -u 25 \
    --length_required 50 --trim_poly_g -h fp_in74/${S}_fastp.html -j fp_in74/${S}_fastp.json; }
fps SRR41463493 &
fps SRR41463482 &
wait
# 2) x10_RLB（drv71.sh x_single 同 recipe）
x10(){ local S=$1
  timed trim_x10_RLB $S cutadapt -j 4 -O 13 -e 0.1 -n 3 \
    -g X${TSOF_RLB} -g X${TSOR_RLB} -g X${RT19} \
    -a ${TSOR_RLB}X -a ${TSOF_RLB}X -a ${PCRR}X \
    --quiet -o out74/${S}_x10_RLB_R1.fastq.gz fp_in74/${S}_fp_R1.fastq.gz; }
x10 SRR41463493 &
x10 SRR41463482 &
wait
# 3) trimTSO_RLB（drv70_paper.sh trim_single 同 recipe）
prlb(){ local S=$1
  mkdir -p work74/${S}_trimTSO_RLB
  timed trim_trimTSO_RLB $S $PB -i fp_in74/${S}_fp_R1.fastq.gz -o work74/${S}_trimTSO_RLB/t1 -f $FARLB -l 0 -r -p -t 4 && \
  gzip -f work74/${S}_trimTSO_RLB/t1.fastq && mv -f work74/${S}_trimTSO_RLB/t1.fastq.gz out74/${S}_trimTSO_RLB_R1.fastq.gz && log "TRIM_MOVED $S trimTSO_RLB"; }
prlb SRR41463493 &
prlb SRR41463482 &
wait
# 4) 採点（run_eb1129_paper_dec.py verbatim・単端 R2=R1）
for S in SRR41463493 SRR41463482; do
  t0=$(date +%s)
  python3 work/ext72/scripts/run_eb1129_paper_dec.py $S \
    none:fp_in74/${S}_fp_R1.fastq.gz:fp_in74/${S}_fp_R1.fastq.gz \
    trimTSO_RLB:out74/${S}_trimTSO_RLB_R1.fastq.gz:out74/${S}_trimTSO_RLB_R1.fastq.gz \
    x10_RLB:out74/${S}_x10_RLB_R1.fastq.gz:out74/${S}_x10_RLB_R1.fastq.gz \
    > score74/eb74_${S}.tsv 2>score74/eb74_${S}.err
  rc=$?; t1=$(date +%s)
  echo -e "score74\t$S\t$((t1-t0))\t$rc" >> $T; log "score74 $S rc=$rc"
done
log DRV74_ALL_DONE
echo DRV74_ALL_DONE
