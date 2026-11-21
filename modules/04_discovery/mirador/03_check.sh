#!/usr/bin/env bash
set -euo pipefail

cd "$(dirname "$0")/../../.."
OUT=modules/04_discovery/mirador/results/run
test -s "$OUT/summary.txt" || { echo "未找到完成摘要" >&2; exit 1; }
test -f "$OUT/finalAnnotatedCandidates.csv" || { echo "未找到最终候选表" >&2; exit 1; }
cat "$OUT/summary.txt"
echo "最终候选表：$OUT/finalAnnotatedCandidates.csv"
