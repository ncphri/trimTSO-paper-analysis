set -u
W=work/ext64; D23=/home/ngsuser/Documents/230327Fastq
PC=work/ext62/scripts
cp $PC/posclass62u.py $W/scripts/
log(){ echo "[$(date +%T)] $*"; }
# 1) salvage R1 (partial inflate, 破損点まで)
zcat $D23/20220026_S13_L001_R1_001.fastq.gz > $W/in/20220026_S13_R1_salvaged.fastq 2>$W/logs/zcat_r1.err
log "zcat_R1_rc=$? (gzip err in logs/zcat_r1.err)"; ls -la $W/in/20220026_S13_R1_salvaged.fastq
# 2) R2 完全解凍 (gzip -t rc=0 確認済)
gzip -dc $D23/20220026_S13_L001_R2_001.fastq.gz > $W/in/20220026_S13_R2_full.fastq 2>$W/logs/gz_r2.err
log "gunzip_R2_rc=$?"; ls -la $W/in/20220026_S13_R2_full.fastq
# 3) md5 記録 (平文化ファイル)
md5sum $W/in/*.fastq > $W/out/md5_salvage.txt; log "md5_salvage done"
# 4) 分類器再走 (62 と同一レシピ posclass62u)
rm -f $W/out/posclass64_s13.tsv
python3 $W/scripts/posclass62u.py 20220026_S13_raw_rerun none $W/in/20220026_S13_R1_salvaged.fastq $W/in/20220026_S13_R2_full.fastq $W/out/posclass64_s13.tsv > $W/logs/pc64.log 2>&1
log "posclass64_rc=$?"; cat $W/out/posclass64_s13.tsv; tail -2 $W/logs/pc64.log
# 5) md5 ベースライン post (62 の 96 ファイル)
md5sum -c $W/../ext62/baseline_pre.md5 2>&1 | grep -v ": OK$" > $W/out/baseline_post_bad.txt; log "baseline_nonOK_lines=$(wc -l < $W/out/baseline_post_bad.txt)"
md5sum $D23/20220026_S13_L001_R1_001.fastq.gz $D23/20220026_S13_L001_R2_001.fastq.gz > $W/out/md5_rerun_post.txt
diff <(cut -d" " -f1 $W/out/md5_rerun_pre.txt) <(cut -d" " -f1 $W/out/md5_rerun_post.txt) && log "MD5_PRE_POST_MATCH"
log DONE
