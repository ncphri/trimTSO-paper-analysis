#!/bin/bash
# c60_setup.sh — ext60 Phase A: md5 ベースライン（参照既存領域）＋ 挿入源ゲノム 10 本再取得
#   背景 = .32 /tmp 全消去（2026-12-08 17:45 頃のホスト再起動）で ext19 genomes ＋
#   real_insert_hist.tsv ＋ poolJ データが消滅。ext58 が同一レシピ再構築を実証済み
#   （バイナリ md5 ビット一致・fastp 10/10 完全一致・lost 10/10 一致）なので
#   同一路で poolJ 側の再構築と新基準採点の全アーム統一版を作る。
# 書き込み = work/ext60/ のみ（新規）。参照のみ既存領域（58 配下・raw・adapters・DB）。
set -u
W=work/ext60
RAW14=/home/ngsuser/Documents/261014Fastq
RAW23=/home/ngsuser/Documents/230327Fastq
RAW29=/home/ngsuser/Documents/261029Fastq
G=$W/data/genomes
LOG=$W/logs/setup.log
mkdir -p $W/logs $G $W/bin $W/fa $W/data
: > $LOG

# ── md5 ベースライン（参照既存領域・実行前後毎回照合）──
BASE=$W/baseline_files.txt
{
  ls -1 work/ext58/fp_in/*_fp_R1.fastq.gz work/ext58/fp_in/*_fp_R2.fastq.gz
  echo work/ext58/bin/trimTSO
  echo work/ext58/bin/bin_md5.txt /arms/adapters/TSO2H2.fa /arms/adapters/TSO2H2.fa.md5
  echo $RAW29/analysis/adapters/PaFuM2_adapters_noTSO.fa
  echo /home/ngsuser/DB/kraken2-db/k2_pluspf_20260226/seqid2taxid.map
  echo $RAW29/S20260277-N_S1_L001_R1_001.fastq.gz $RAW29/S20260277-N_S1_L001_R2_001.fastq.gz
  echo $RAW29/S20260283-T_S7_L001_R1_001.fastq.gz $RAW29/S20260283-T_S7_L001_R2_001.fastq.gz
  echo $RAW29/S20260289-C_S13_L001_R1_001.fastq.gz $RAW29/S20260289-C_S13_L001_R2_001.fastq.gz
  echo $RAW29/S20260313-T_S37_L001_R1_001.fastq.gz $RAW29/S20260313-T_S37_L001_R2_001.fastq.gz
  echo $RAW14/NC_S96_L001_R1_001.fastq.gz $RAW14/NC_S96_L001_R2_001.fastq.gz
  echo $RAW14/S20260175-T_S1_L001_R1_001.fastq.gz $RAW14/S20260175-T_S1_L001_R2_001.fastq.gz
  echo $RAW14/S20260176-F_S2_L001_R1_001.fastq.gz $RAW14/S20260176-F_S2_L001_R2_001.fastq.gz
  echo $RAW23/20220010_S2_L001_R1_001.fastq.gz $RAW23/20220010_S2_L001_R2_001.fastq.gz
  echo $RAW23/20220011_S3_L001_R1_001.fastq.gz $RAW23/20220011_S3_L001_R2_001.fastq.gz
  echo $RAW23/20220012_S4_L001_R1_001.fastq.gz $RAW23/20220012_S4_L001_R2_001.fastq.gz
} | sort -u > $BASE
md5sum $(cat $BASE) > $W/md5_pre.txt 2> $W/md5_pre.err
echo "MD5_PRE_N=$(wc -l < $W/md5_pre.txt) rc=$?" | tee -a $LOG

# ── 挿入源ゲノム 10 本再取得（ext17/19 記録 accession・efetch）──
: > $W/logs/fetch.log
while read ACC TAX NAME WFLAG; do
  F=$G/${TAX}_${NAME}.fa
  if [ -s $F ]; then echo "SKIP $TAX $NAME" >> $W/logs/fetch.log; continue; fi
  case $TAX in
    9606) URL="https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=${ACC}&rettype=fasta&retmode=text&seq_start=1&seq_stop=5000000";;
    *)    URL="https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=${ACC}&rettype=fasta&retmode=text";;
  esac
  curl -s --max-time 300 "$URL" -o $F
  rc=$?
  n=$(grep -v '^>' $F 2>/dev/null | tr -d '\n' | wc -c)
  echo "FETCH $TAX $NAME $ACC rc=$rc bases=$n" >> $W/logs/fetch.log
  sleep 1
done <<'EOF'
NC_045512.2 2697049 SARS-CoV-2 full
NC_001803.1 208893 RSV-A full
NC_001617.1 147711 RhinovirusA full
NC_007605.1 10376 EBV full
NC_002076.2 687340 TTV full
NC_001526.4 333760 HPV16 full
NC_060925.1 9606 human_chr1 win
NZ_CP028415.1 28037 Smitis full
NZ_CP019721.1 29466 Vparvula full
NZ_CP042464.1 165179 Pcopri full
EOF
echo "FETCH_DONE" >> $W/logs/fetch.log
md5sum $G/*.fa > $W/data/genomes_md5.txt
echo "GENOMES_N=$(ls $G/*.fa | wc -l)" | tee -a $LOG
cat $W/logs/fetch.log
