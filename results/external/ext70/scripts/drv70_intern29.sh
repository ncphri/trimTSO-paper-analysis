
set -u
W=work/ext70
rm -rf $W/intern
mkdir -p $W/intern/out $W/intern/work $W/intern/score
LOG=$W/logs/intern70.log; T=$W/times_intern70.tsv
printf 'step\tsample\tsec\trc\n' > $T
log(){ echo "[$(date '+%F %T')] $*" >> $LOG; }
PB=$W/bin/trimTSO
FAH2=$W/fa/TSO2H2.fa; FARLB=$W/fa/TSO2H2_paperRLB.fa
D29=/home/ngsuser/Documents/261029Fastq
for S in S20260277-N_S1 S20260283-T_S7; do
  R1=$D29/${S}_L001_R1_001.fastq.gz; R2=$D29/${S}_L001_R2_001.fastq.gz
  for A in trimTSO trimTSO_RLB; do
    case $A in trimTSO) FA=$FAH2;; *) FA=$FARLB;; esac
    O1=$W/intern/out/${S}_${A}_R1.fastq.gz
    [ -s $O1 ] && continue
    mkdir -p $W/intern/work/${S}_${A}
    t0=$(date +%s)
    $PB -i $R1 -I $R2 -o $W/intern/work/${S}_${A}/t1 -O $W/intern/work/${S}_${A}/t2 -s $W/intern/work/${S}_${A}/ts -f $FA -l 0 -r -p -t 4 >> $LOG 2>&1
    rc=$?; t1=$(date +%s); echo -e "trim_$A\t$S\t$((t1-t0))\t$rc" >> $T; log "trim_$A $S rc=$rc sec=$((t1-t0))"
    [ $rc -ne 0 ] && continue
    gzip -f $W/intern/work/${S}_${A}/t1.fastq $W/intern/work/${S}_${A}/t2.fastq $W/intern/work/${S}_${A}/ts.fastq
    mv -f $W/intern/work/${S}_${A}/t1.fastq.gz $O1
    mv -f $W/intern/work/${S}_${A}/t2.fastq.gz $W/intern/out/${S}_${A}_R2.fastq.gz
    mv -f $W/intern/work/${S}_${A}/ts.fastq.gz $W/intern/out/${S}_${A}_ts.fastq.gz
  done
  python3 $W/scripts/run_eb1129.py INT_$S none:$R1:$R2 trimTSO:$W/intern/out/${S}_trimTSO_R1.fastq.gz:$W/intern/out/${S}_trimTSO_R2.fastq.gz trimTSO_RLB:$W/intern/out/${S}_trimTSO_RLB_R1.fastq.gz:$W/intern/out/${S}_trimTSO_RLB_R2.fastq.gz > $W/intern/score/ebOUR_$S.tsv 2>>$LOG
  log "EBOUR $S rc=$?"
  python3 $W/scripts/run_eb1129_paper.py INT_$S none:$R1:$R2 trimTSO:$W/intern/out/${S}_trimTSO_R1.fastq.gz:$W/intern/out/${S}_trimTSO_R2.fastq.gz trimTSO_RLB:$W/intern/out/${S}_trimTSO_RLB_R1.fastq.gz:$W/intern/out/${S}_trimTSO_RLB_R2.fastq.gz > $W/intern/score/ebRLB_$S.tsv 2>>$LOG
  log "EBRLB $S rc=$?"
done
echo INTERN29_DONE >> $LOG
