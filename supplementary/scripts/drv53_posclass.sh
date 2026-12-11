#!/bin/bash
# drv53_posclass.sh — manifest.tsv → posclass53.py 並列実行（-P 6）・rc 記録
set -u
BASE=work/ext53
OUT=$BASE/out/posclass53_counts.tsv
: > "$OUT"
python3 - <<'EOF' > work/ext53/work/jobs.tsv
import collections
jobs = collections.OrderedDict()
for l in open("work/ext53/work/manifest.tsv"):
    g,S,arm,m,path = l.rstrip("\n").split("\t")
    k = (g,S,arm)
    jobs.setdefault(k, {})[m] = path
for (g,S,arm),mm in jobs.items():
    if "1" in mm and "2" in mm:
        print(f"{g}\t{S}\t{arm}\t{mm['1']}\t{mm['2']}")
EOF
wc -l work/ext53/work/jobs.tsv
: > $BASE/logs/posclass53_rc.tsv
cat work/ext53/work/jobs.tsv | xargs -d '\n' -P 6 -I{} bash -c '
  IFS=$'"'"'\t'"'"' read -r G S A R1 R2 <<< "{}"
  t0=$(date +%s)
  python3 work/ext53/scripts/posclass53.py "$G" "$S" "$A" "$R1" "$R2" '"$OUT"' >> work/ext53/logs/posclass53.log 2>&1
  rc=$?
  echo -e "$G\t$S\t$A\trc=$rc\t$(( $(date +%s) - t0 ))s" >> work/ext53/logs/posclass53_rc.tsv
'
echo "DRV53_JOBS=$(wc -l < work/ext53/logs/posclass53_rc.tsv)"
echo "NONZERO_RC:"; grep -v "rc=0" work/ext53/logs/posclass53_rc.tsv || echo "(none)"
echo "ROWS=$(wc -l < $OUT)"
echo DRV53_POSCLASS_DONE
