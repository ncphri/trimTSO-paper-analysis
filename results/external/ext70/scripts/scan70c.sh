
set -u
cd work/ext70
CANDS="ourTSOF=AAGCAGTGGTATCAACGCAGAGTACATGGG,ourTSOR=CCCATGTACTCTGCGTTGATACCACTGCTT,paperSSP=GCTAATCATTGCAAGCAGTGGTATCAACGCAGAGTACATGGG,paperSSPrc=CCCATGTACTCTGCGTTGATACCACTGCTTGCAATGATTAGC,paperRLBtso=GCTAATCATTGCTTTTTCGTGCGCCGCTTCAACATGGG,paperRLBtsorc=CCCATGTTGAAGCGGCGCACGAAAAAGCAATGATTAGC"
b(){ python3 scripts/end70c.py "$1" "$2" "$CANDS" > "scan/end70c_$2_$(basename $1).tsv" 2>"scan/end70c_$2_$(basename $1).err"; echo "C_DONE $2 $(basename $1) rc=$?" >> logs/scan70c.log; }
while [ ! -s logs/scan70b2.log ] || ! grep -q SCAN70B2_ALL_DONE logs/scan70b2.log; do sleep 10; done
b raw/SRR41469199_1.fastq EXT_HCM31 &
b raw/SRR41469199_2.fastq EXT_HCM31 &
b raw/SRR41469200_1.fastq EXT_HCM107 &
b raw/SRR41469200_2.fastq EXT_HCM107 &
b raw/SRR41469201_1.fastq EXT_HCM11 &
b raw/SRR41469201_2.fastq EXT_HCM11 &
b raw/SRR40853910.fastq EXT_RVA100s &
b raw/SRR40863182.fastq EXT_RVA13s &
b raw/SRR40853911_1.fastq CTRL_100sI &
b raw/SRR40853911_2.fastq CTRL_100sI &
b raw/SRR40863185_1.fastq CTRL_13sI &
b raw/SRR40863185_2.fastq CTRL_13sI &
wait
echo SCAN70C_ALL_DONE >> logs/scan70c.log
