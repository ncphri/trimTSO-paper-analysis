set -u
cd work/ext74
R70=work/ext70; R71=work/ext71
run(){ python3 scripts/end74.py "$1" "$2" > "scan/end74_$2.tsv" 2>"scan/end74_$2.err"; echo "DONE $2 rc=$? $1" >> logs/scan74.log; }
# --- raw (none baseline) ---
run $R70/raw/SRR40853910.fastq raw_EXT_RVA100s &
run $R70/raw/SRR40863182.fastq raw_EXT_RVA13s &
run $R70/raw/SRR41469199_1.fastq raw_EXT_HCM31_R1 &
run $R70/raw/SRR41469199_2.fastq raw_EXT_HCM31_R2 &
run $R70/raw/SRR41469200_1.fastq raw_EXT_HCM107_R1 &
run $R70/raw/SRR41469200_2.fastq raw_EXT_HCM107_R2 &
run $R70/raw/SRR41469201_1.fastq raw_EXT_HCM11_R1 &
run $R70/raw/SRR41469201_2.fastq raw_EXT_HCM11_R2 &
wait
# --- post-trim arms (residual composition) ---
run $R70/out/EXT_RVA100s_trimTSO_RLB_R1.fastq.gz trim_EXT_RVA100s_trimTSO_RLB_R1 &
run $R71/out/EXT_RVA100s_x10_RLB_R1.fastq.gz trim_EXT_RVA100s_x10_RLB_R1 &
run $R70/out/EXT_RVA13s_trimTSO_RLB_R1.fastq.gz trim_EXT_RVA13s_trimTSO_RLB_R1 &
run $R71/out/EXT_RVA13s_x10_RLB_R1.fastq.gz trim_EXT_RVA13s_x10_RLB_R1 &
run $R70/out/EXT_HCM31_trimTSO_RLB_R1.fastq.gz trim_EXT_HCM31_trimTSO_RLB_R1 &
run $R71/out/EXT_HCM31_x10_RLB_R1.fastq.gz trim_EXT_HCM31_x10_RLB_R1 &
run $R70/out/EXT_HCM31_trimTSO_RLB_R2.fastq.gz trim_EXT_HCM31_trimTSO_RLB_R2 &
run $R71/out/EXT_HCM31_x10_RLB_R2.fastq.gz trim_EXT_HCM31_x10_RLB_R2 &
run $R70/out/EXT_HCM107_trimTSO_RLB_R1.fastq.gz trim_EXT_HCM107_trimTSO_RLB_R1 &
run $R71/out/EXT_HCM107_x10_RLB_R1.fastq.gz trim_EXT_HCM107_x10_RLB_R1 &
run $R70/out/EXT_HCM11_trimTSO_RLB_R1.fastq.gz trim_EXT_HCM11_trimTSO_RLB_R1 &
run $R71/out/EXT_HCM11_x10_RLB_R1.fastq.gz trim_EXT_HCM11_x10_RLB_R1 &
wait
echo SCAN74_ALL_DONE >> logs/scan74.log
