
set -u
cd work/ext70
mv fa/end70.py scripts/ 2>/dev/null
mkdir -p scan
scan(){ local name=$1; shift; for fq in "$@"; do python3 scripts/end70.py "$fq" "$name" > "scan/end70_${name}_$(basename $fq).tsv" 2> "scan/end70_${name}_$(basename $fq).err"; echo "SCAN_DONE $name $fq rc=$?"; done; }
scan EXT_HCM31 raw/SRR41469199_1.fastq raw/SRR41469199_2.fastq &
scan EXT_HCM107 raw/SRR41469200_1.fastq raw/SRR41469200_2.fastq &
scan EXT_RVA100s raw/SRR40853910.fastq &
wait
echo ALL_SCANS_1_DONE
