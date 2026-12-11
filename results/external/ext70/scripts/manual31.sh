
cd work/ext70
W=work/ext70
L=""
for A in none trimTSO trimTSO_RLB trimTSO_NEB redacted x10 x11; do
  if [ $A = none ]; then
    L="$L none:$W/fp_in/EXT_HCM31_fp_R1.fastq.gz:$W/fp_in/EXT_HCM31_fp_R2.fastq.gz"
  else
    [ -s $W/out/EXT_HCM31_${A}_R1.fastq.gz ] && L="$L $A:$W/out/EXT_HCM31_${A}_R1.fastq.gz:$W/out/EXT_HCM31_${A}_R2.fastq.gz"
  fi
done
python3 scripts/run_eb1129_paper.py EXT_HCM31 $L > score/eb1129_RLB_EXT_HCM31.tsv 2>>logs/manual70.log
echo "MANUAL_RLB_HCM31 rc=$?" >> logs/manual70.log
python3 scripts/run_eb1129.py EXT_HCM31 $L > score/eb1129_our_EXT_HCM31.tsv 2>>logs/manual70.log
echo "MANUAL_OUR_HCM31 rc=$?" >> logs/manual70.log
python3 scripts/run_eb1129_paperNEB.py EXT_HCM31 $L > score/eb1129_NEB_EXT_HCM31.tsv 2>>logs/manual70.log
echo "MANUAL_NEB_HCM31 rc=$?" >> logs/manual70.log
