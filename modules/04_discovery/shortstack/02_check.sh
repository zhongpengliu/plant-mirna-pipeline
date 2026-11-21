#!/usr/bin/env bash
set -euo pipefail

cd "$(dirname "$0")/../../.."
OUT=modules/04_discovery/shortstack/results/run
for file in Results.txt Counts.txt alignment_details.tsv; do
  test -s "$OUT/$file" || { echo "结果缺失：$OUT/$file" >&2; exit 1; }
done

awk -F '\t' 'NR==1 {for(i=1;i<=NF;i++) if($i=="MIRNA") col=i; next} col && $col=="Y" {n++} END {if(!col) exit 1; print "MIRNA候选位点：", n+0}' "$OUT/Results.txt"
echo "Counts.txt表头："
head -n 1 "$OUT/Counts.txt"
