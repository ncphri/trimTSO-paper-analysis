#!/bin/bash
# c19_fetch.sh — ext19 §2: 挿入源ゲノム取得
#  ウイルス 6 種 = NCBI efetch 実走（すべて DB k2_pluspf_20260226 seqid2taxid.map 実在確認済み）
#  背景（ヒト・細菌）= work/ext17/genomes を copy（既存領域は読み取りのみ）
# 書き込み = work/ext19/genomes のみ
set -u
G=work/ext19/genomes
mkdir -p $G
LOG=work/ext19/fetch.log
: > $LOG
# acc taxid name
while read ACC TAX NAME; do
  F=$G/${TAX}_${NAME}.fa
  if [ -s $F ]; then echo "SKIP $TAX" >>$LOG; continue; fi
  curl -s --max-time 300 "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=${ACC}&rettype=fasta&retmode=text" -o $F
  rc=$?
  n=$(grep -v '^>' $F 2>/dev/null | tr -d '\n' | wc -c)
  echo "FETCH $TAX $NAME $ACC rc=$rc bases=$n" >>$LOG
  sleep 1
done <<'EOF'
NC_045512.2 2697049 SARS-CoV-2
NC_001803.1 208893 RSV-A
NC_005884.1 270673 HRV-A
NC_007605.1 10376 EBV
NC_002076.2 687340 TTV
NC_001526.4 333760 HPV16
EOF
# 背景ゲノム（c17 実走済み・read-only copy）
for t in 9606_human_chr1 28037_Smitis 29466_Vparvula 165179_Pcopri 484_Nflavescens; do
  if [ ! -s $G/$t.fa ]; then cp work/ext17/genomes/$t.fa $G/$t.fa; echo "COPY $t rc=$?" >>$LOG; fi
done
# accession が DB seqid2taxid.map に実在することの確認（truth 有効性）
D=/home/ngsuser/DB/kraken2-db/k2_pluspf_20260226
while read ACC TAX NAME; do
  hit=$(grep -m1 "|$ACC" $D/seqid2taxid.map | head -1)
  echo "DBCHK $TAX $ACC -> ${hit:-MISSING}" >>$LOG
done <<'EOF'
NC_045512.2 2697049 SARS-CoV-2
NC_001803.1 208893 RSV-A
NC_005884.1 270673 HRV-A
NC_007605.1 10376 EBV
NC_002076.2 687340 TTV
NC_001526.4 333760 HPV16
EOF
echo FETCH_DONE >>$LOG
cat $LOG
