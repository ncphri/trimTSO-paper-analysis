#!/bin/bash
# setup66.sh — ext66 準備: ディレクトリ・md5ベースライン(pre)・記録値md5検証・65 final/コピー・消費物コピー
# 書き込み = work/ext66/ のみ。work/ext65 は読み取り＋md5一致確認のみ。
set -u
W=work/ext66
S65=work/ext65
mkdir -p $W/in $W/fp_in $W/bin $W/fa $W/scripts $W/out $W/logs $W/work $W/score $W/k2 $W/ts8 $W/names $W/out/posclass
LOG=$W/logs/setup.log
log(){ echo "[$(date '+%F %T')] $*" >> $LOG; }

# ── 1. 65 final/ の md5 を 65 記録値で検証（読み取り）──
( cd / && md5sum -c $S65/out/md5_final_pub.txt ) > $W/out/md5check_65final_pre.txt 2>&1
RC65=$?
log "md5sum -c 65 final rc=$RC65 ok=$(grep -c ': OK' $W/out/md5check_65final_pre.txt) fail=$(grep -cv ': OK' $W/out/md5check_65final_pre.txt)"

# ── 2. ベースライン pre（65 final 32 ＋ 消費物）──
md5sum $S65/final/*.pub.fastq.gz > $W/baseline_pre.md5 2>$W/baseline_pre.err
md5sum work/ext58/bin/trimTSO \
       /arms/adapters/TSO2H2.fa \
       /arms/adapters/TSO2.fa \
       work/ext58/scripts/x10.sh \
       work/ext58/scripts/run_eb1129.py \
       work/ext62/scripts/posclass62.py \
       /home/ngsuser/Documents/261029Fastq/analysis/adapters/PaFuM2_adapters_noTSO.fa \
       $S65/out/stage_table.tsv \
       $S65/out/md5_final_pub.txt \
       $S65/ht2/20220010_S2.mapped_names $S65/ht2/20220011_S3.mapped_names $S65/ht2/20220012_S4.mapped_names $S65/ht2/NC_S96.mapped_names $S65/ht2/S20260175-T_S1.mapped_names $S65/ht2/S20260176-F_S2.mapped_names $S65/ht2/S20260277-N_S1.mapped_names $S65/ht2/S20260283-T_S7.mapped_names $S65/ht2/S20260289-C_S13.mapped_names $S65/ht2/S20260299-U_S23.mapped_names $S65/ht2/S20260307-N_S31.mapped_names $S65/ht2/S20260308-N_S32.mapped_names $S65/ht2/S20260313-T_S37.mapped_names $S65/ht2/S20260318-T_S42.mapped_names $S65/ht2/S20260320-T_S44.mapped_names $S65/ht2/S20260321-N_S45.mapped_names \
       $S65/k2/20220010_S2.euk_names.txt $S65/k2/20220011_S3.euk_names.txt $S65/k2/20220012_S4.euk_names.txt $S65/k2/NC_S96.euk_names.txt $S65/k2/S20260175-T_S1.euk_names.txt $S65/k2/S20260176-F_S2.euk_names.txt $S65/k2/S20260277-N_S1.euk_names.txt $S65/k2/S20260283-T_S7.euk_names.txt $S65/k2/S20260289-C_S13.euk_names.txt $S65/k2/S20260299-U_S23.euk_names.txt $S65/k2/S20260307-N_S31.euk_names.txt $S65/k2/S20260308-N_S32.euk_names.txt $S65/k2/S20260313-T_S37.euk_names.txt $S65/k2/S20260318-T_S42.euk_names.txt $S65/k2/S20260320-T_S44.euk_names.txt $S65/k2/S20260321-N_S45.euk_names.txt \
       >> $W/baseline_pre.md5 2>>$W/baseline_pre.err
log "baseline_pre lines=$(wc -l < $W/baseline_pre.md5) err=$(wc -c < $W/baseline_pre.err)bytes"

# ── 3. 記録値 md5 検証 ──
chk(){ grep -c "^$1" $W/baseline_pre.md5; }
TSO_OK=$(chk 34bcde74d93734afc24bb7bfe168e63b)
H2_OK=$(chk 6a62d40cc5965e429d09807f73bd457f); T2_OK=$(chk 584d54435a810348a2c7b03134fa84f2)
X10_OK=$(chk 02349d83bc82f5413c265ecf2ee76e66); EB_OK=$(chk 7f3384ae362c6b0a1bda1035e5afcf0b)
POS_OK=$(chk e347124659b1794bc8a0b76c27e95645); AD_OK=$(chk 461a3369dd2c4633138681cc6ce80fb3)
log "md5records: trimTSO=$TSO_OK H2=$H2_OK T2=$T2_OK x10=$X10_OK eb=$EB_OK pos=$POS_OK adap=$AD_OK"
if [ "$TSO_OK" = 1 ] && [ "$H2_OK" = 1 ] && [ "$T2_OK" = 1 ] && [ "$X10_OK" = 1 ] && [ "$EB_OK" = 1 ] && [ "$POS_OK" = 1 ] && [ "$AD_OK" = 1 ]; then
  log ALL_KEY_MD5_MATCH_RECORDS
else
  log KEY_MD5_MISMATCH_ABORT; exit 1
fi

# ── 4. 65 final/ → in/ コピー＋コピー後 md5 検証 ──
cp $S65/final/*.pub.fastq.gz $W/in/
RC=$?
( cd $W/in && md5sum -c <(sed 's#  work/ext65/final/#  #' $S65/out/md5_final_pub.txt) ) > $W/out/md5check_in_copy.txt 2>&1
RCC=$?
log "copy65 rc=$RC verify_copy rc=$RCC ok=$(grep -c ': OK' $W/out/md5check_in_copy.txt) fail=$(grep -cv ': OK' $W/out/md5check_in_copy.txt)"
[ $RCC -ne 0 ] && { log COPY_VERIFY_ABORT; exit 1; }

# ── 5. 消費物コピー（自前領域で走らせる＝ext68 と同方針）──
cp work/ext58/bin/trimTSO $W/bin/trimTSO
cp /arms/adapters/TSO2H2.fa $W/fa/TSO2H2.fa
cp /arms/adapters/TSO2.fa $W/fa/TSO2.fa
cp work/ext58/scripts/x10.sh $W/scripts/x10.sh
cp work/ext58/scripts/run_eb1129.py $W/scripts/run_eb1129.py
cp work/ext62/scripts/posclass62.py $W/scripts/posclass62.py
cp /home/ngsuser/Documents/261029Fastq/analysis/adapters/PaFuM2_adapters_noTSO.fa $W/fa/PaFuM2_adapters_noTSO.fa
md5sum $W/bin/* $W/fa/* $W/scripts/x10.sh $W/scripts/run_eb1129.py $W/scripts/posclass62.py > $W/copy_md5.txt
log "copies: $(grep -cE '34bcde74|59ee7441|6a62d40c|584d5443|02349d83|7f3384ae|e3471246|461a3369' $W/copy_md5.txt)/9 match records"

# ── 6. バージョン記録 ──
{
  echo "fastp: $(/usr/local/bin/fastp --version 2>&1 | head -1)"
  echo "cutadapt: $(cutadapt --version 2>&1)"
  echo "python3: $(python3 --version 2>&1)"
  echo "g++: $(g++ --version 2>/dev/null | head -1)"
  set +u
source /home/ngsuser/miniforge3/etc/profile.d/conda.sh; conda activate metagenome_virus-assembly
set -u
  echo "kraken2: $(kraken2 --version 2>&1 | head -1)"
  echo "DB: k2_pluspf_20260226 (k=35 l=31)"
} > $W/out/versions66.txt 2>&1
log "SETUP66_DONE"
echo SETUP66_DONE
