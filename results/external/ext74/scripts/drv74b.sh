set -u
cd work/ext74
SRC=work/ext70
T=times_run74b.tsv
[ -s $T ] || printf 'step\tsample\tsec\trc\n' > $T
log(){ echo "[$(date '+%F %T')] $*" >> logs/run74b.log; }
PB=$SRC/bin/trimTSO
FARLB=$SRC/fa/TSO2H2_paperRLB.fa
TSOF_RLB=GCTAATCATTGCTTTTTCGTGCGCCGCTTCAACATGGG
TSOR_RLB=CCCATGTTGAAGCGGCGCACGAAAAAGCAATGATTAGC
RT19=TTTTTCGTGCGCCGCTTCAAC
PCRR=GTTGAAGCGGCGCACGAAAAA
mkdir -p rawin74 out74b score74b work74b
# 入力: 生 fastq を gz 化（PB 入力形式統一）
for S in SRR41463493 SRR41463482; do
  [ -s rawin74/${S}.fastq.gz ] || gzip -c raw/$S.fastq > rawin74/${S}.fastq.gz
done
for S in SRR40853910 SRR40863182; do
  [ -s rawin74/${S}.fastq.gz ] || gzip -c $SRC/raw/$S.fastq > rawin74/${S}.fastq.gz
done
x10(){ local S=$1 IN=$2
  [ -s out74b/${S}_x10_RLB_R1.fastq.gz ] && { log "X_SKIP $S"; return 0; }
  local t0=$(date +%s)
  cutadapt -j 4 -O 13 -e 0.1 -n 3 \
    -g X${TSOF_RLB} -g X${TSOR_RLB} -g X${RT19} \
    -a ${TSOR_RLB}X -a ${TSOF_RLB}X -a ${PCRR}X \
    --quiet -o out74b/${S}_x10_RLB_R1.fastq.gz $IN >> logs/run74b.log 2>&1
  local rc=$?; local t1=$(date +%s)
  echo -e "trim_x10_RLB\t$S\t$((t1-t0))\t$rc" >> $T; log "trim_x10_RLB $S rc=$rc"; }
prlb(){ local S=$1 IN=$2
  [ -s out74b/${S}_trimTSO_RLB_R1.fastq.gz ] && { log "P_SKIP $S"; return 0; }
  mkdir -p work74b/$S
  local t0=$(date +%s)
  $PB -i $IN -o work74b/$S/t1 -f $FARLB -l 0 -r -p -t 4 >> logs/run74b.log 2>&1
  local rc=$?
  [ $rc -eq 0 ] && gzip -f work74b/$S/t1.fastq && mv -f work74b/$S/t1.fastq.gz out74b/${S}_trimTSO_RLB_R1.fastq.gz
  local t1=$(date +%s)
  echo -e "trim_trimTSO_RLB\t$S\t$((t1-t0))\t$rc" >> $T; log "trim_trimTSO_RLB $S rc=$rc"; }
x10  cand493 rawin74/SRR41463493.fastq.gz &
x10  cand482 rawin74/SRR41463482.fastq.gz &
x10  EXT_RVA100s rawin74/SRR40853910.fastq.gz &
x10  EXT_RVA13s rawin74/SRR40863182.fastq.gz &
wait
prlb cand493 rawin74/SRR41463493.fastq.gz &
prlb cand482 rawin74/SRR41463482.fastq.gz &
prlb EXT_RVA100s rawin74/SRR40853910.fastq.gz &
prlb EXT_RVA13s rawin74/SRR40863182.fastq.gz &
wait
for S in cand493 cand482 EXT_RVA100s EXT_RVA13s; do
  case $S in cand493) IN=rawin74/SRR41463493.fastq.gz;; cand482) IN=rawin74/SRR41463482.fastq.gz;;
    EXT_RVA100s) IN=rawin74/SRR40853910.fastq.gz;; EXT_RVA13s) IN=rawin74/SRR40863182.fastq.gz;; esac
  t0=$(date +%s)
  python3 work/ext72/scripts/run_eb1129_paper_dec.py $S \
    none:$IN:$IN \
    trimTSO_RLB:out74b/${S}_trimTSO_RLB_R1.fastq.gz:out74b/${S}_trimTSO_RLB_R1.fastq.gz \
    x10_RLB:out74b/${S}_x10_RLB_R1.fastq.gz:out74b/${S}_x10_RLB_R1.fastq.gz \
    > score74b/eb74b_${S}.tsv 2>score74b/eb74b_${S}.err
  rc=$?; t1=$(date +%s)
  echo -e "score74b\t$S\t$((t1-t0))\t$rc" >> $T; log "score74b $S rc=$rc"
done
log DRV74B_ALL_DONE
echo DRV74B_ALL_DONE
