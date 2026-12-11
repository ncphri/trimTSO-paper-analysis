
cd work/ext70
D23=/home/ngsuser/Documents/230327Fastq; D14=/home/ngsuser/Documents/261014Fastq; D29=/home/ngsuser/Documents/261029Fastq
cat > baseline.list <<EOF
$D23/20220010_S2_L001_R1_001.fastq.gz
$D23/20220011_S3_L001_R1_001.fastq.gz
$D23/20220012_S4_L001_R1_001.fastq.gz
$D14/NC_S96_L001_R1_001.fastq.gz
$D14/S20260175-T_S1_L001_R1_001.fastq.gz
$D14/S20260176-F_S2_L001_R1_001.fastq.gz
$D29/analysis/adapters/PaFuM2_adapters_noTSO.fa
$D29/analysis/adapters/PaFuM2_adapters_all.fa
EOF
md5sum $(cat baseline.list) > baseline_pre.md5 && echo BASELINE_PRE_OK n=$(wc -l < baseline_pre.md5)
