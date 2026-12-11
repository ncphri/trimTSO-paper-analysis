set -u
cd work/ext74
R70=work/ext70
b(){ python3 scripts/end74b.py "$1" "$2" > "scan/end74b_$2.tsv" 2>"scan/end74b_$2.err"; echo "DONE $2 rc=$? $1" >> logs/scan74b.log; }
# raw (definitive end-fragment signature, full windows)
b $R70/raw/SRR40853910.fastq rawB_EXT_RVA100s &
b $R70/raw/SRR40863182.fastq rawB_EXT_RVA13s &
b $R70/raw/SRR41469199_1.fastq rawB_EXT_HCM31_R1 &
b $R70/raw/SRR41469200_1.fastq rawB_EXT_HCM107_R1 &
b $R70/raw/SRR41469201_1.fastq rawB_EXT_HCM11_R1 &
wait
# fp_in = actual pipeline input (metric baseline)
b $R70/fp_in/EXT_RVA100s_fp_R1.fastq.gz fpinB_EXT_RVA100s &
b $R70/fp_in/EXT_RVA13s_fp_R1.fastq.gz fpinB_EXT_RVA13s &
b $R70/fp_in/EXT_HCM31_fp_R1.fastq.gz fpinB_EXT_HCM31_R1 &
b $R70/fp_in/EXT_HCM31_fp_R2.fastq.gz fpinB_EXT_HCM31_R2 &
b $R70/fp_in/EXT_HCM107_fp_R1.fastq.gz fpinB_EXT_HCM107_R1 &
b $R70/fp_in/EXT_HCM11_fp_R1.fastq.gz fpinB_EXT_HCM11_R1 &
wait
# residuals of trimTSO_RLB / x10_RLB
b $R70/out/EXT_RVA100s_trimTSO_RLB_R1.fastq.gz resB_EXT_RVA100s_trimTSO_RLB &
b work/ext71/out/EXT_RVA100s_x10_RLB_R1.fastq.gz resB_EXT_RVA100s_x10_RLB &
b $R70/out/EXT_RVA13s_trimTSO_RLB_R1.fastq.gz resB_EXT_RVA13s_trimTSO_RLB &
b work/ext71/out/EXT_RVA13s_x10_RLB_R1.fastq.gz resB_EXT_RVA13s_x10_RLB &
b $R70/out/EXT_HCM31_trimTSO_RLB_R1.fastq.gz resB_EXT_HCM31_trimTSO_RLB_R1 &
b work/ext71/out/EXT_HCM31_x10_RLB_R1.fastq.gz resB_EXT_HCM31_x10_RLB_R1 &
b $R70/out/EXT_HCM107_trimTSO_RLB_R1.fastq.gz resB_EXT_HCM107_trimTSO_RLB_R1 &
b work/ext71/out/EXT_HCM107_x10_RLB_R1.fastq.gz resB_EXT_HCM107_x10_RLB_R1 &
b $R70/out/EXT_HCM11_trimTSO_RLB_R1.fastq.gz resB_EXT_HCM11_trimTSO_RLB_R1 &
b work/ext71/out/EXT_HCM11_x10_RLB_R1.fastq.gz resB_EXT_HCM11_x10_RLB_R1 &
wait
echo SCAN74B_ALL_DONE >> logs/scan74b.log
