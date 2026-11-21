#!/usr/bin/env bash
# 03 第 02 步：建立 Bowtie 1 索引
set -euo pipefail

root="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/../../.." && pwd)"
source "$root/scripts/project.sh"
cd "$root"
OUT=modules/03_reference/results
test -s "$OUT/genome.fa.fai" || { echo "请先运行 01_check.sh" >&2; exit 1; }
for report in "$OUT"/*.issues.tsv; do
  test ! -s "$report" || { echo "参考文件仍有问题：$report" >&2; exit 1; }
done
mkdir -p "$OUT/indexes" modules/03_reference/logs

mirna_env mirna-mirdp2 bowtie-build --threads "$MIRNA_THREADS" \
  "$MIRNA_GENOME_FASTA" "$OUT/indexes/genome" \
  > modules/03_reference/logs/02_bowtie_build.log 2>&1

mirna_env mirna-mirdp2 bowtie-inspect -n "$OUT/indexes/genome" > "$OUT/index_contigs.txt"
diff -u <(cut -f1 "$OUT/genome.fa.fai" | sort) <(sort "$OUT/index_contigs.txt")
echo "Bowtie 索引建立并核对通过。"
