
cd work/ext70/scan
for f in end70_EXT_HCM31_SRR41469199_1.fastq.tsv end70_EXT_HCM31_SRR41469199_2.fastq.tsv end70_EXT_HCM107_SRR41469200_1.fastq.tsv end70_EXT_HCM107_SRR41469200_2.fastq.tsv end70_EXT_RVA100s_SRR40853910.fastq.tsv; do
  echo "===== $f"
  head -1 $f
  awk -F'\t' '!/^#/ && ($5>1000 || $3>0 || $4>0){print $1" n5_13="$3" n3_13="$4" nany13="$5; print "  h5="$6; print "  h3="$7}' $f
done
