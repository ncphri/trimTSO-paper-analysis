
set -u
cd work/ext70
export NCBI_HOME=$HOME
dl(){
  local acc=$1 name=$2
  local t0=$(date +%s)
  prefetch --output-file /dev/null $acc >> logs/dl.log 2>&1; local rc1=$?
  fastq-dump --split-3 --outdir raw $acc > /dev/null 2>> logs/dl.log; local rc2=$?
  local t1=$(date +%s)
  echo -e "$name\t$acc\tprefetch=$rc1\tfqdump=$rc2\tsec=$((t1-t0))" >> times_dl.tsv
}
: > times_dl.tsv
for pair in "SRR41469199 EXT_HCM31" "SRR41469200 EXT_HCM107" "SRR41469201 EXT_HCM11" "SRR40853910 EXT_RVA100s" "SRR40863182 EXT_RVA13s" "SRR40853911 CTRL_100sI" "SRR40863185 CTRL_13sI"; do
  set -- $pair; dl $1 $2
done
ls -la raw/ > raw_listing.txt
md5sum raw/* > raw_md5.txt
echo DL_ALL_DONE >> times_dl.tsv
