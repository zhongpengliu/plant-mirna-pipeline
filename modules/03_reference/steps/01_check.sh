#!/usr/bin/env bash
# 03 第 01 步：检查基因组 FASTA 与注释 GFF3
set -euo pipefail

root="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/../../.." && pwd)"
source "$root/scripts/project.sh"
cd "$root"
OUT=modules/03_reference/results
mkdir -p "$OUT"

references=("${MIRNA_GENOME_FASTA:?请填写基因组}" "${MIRNA_GENE_GFF3:?请填写基因注释}")
annotations=("$MIRNA_GENE_GFF3")
if [[ -n "${MIRNA_TE_GFF:-}" ]]; then
  references+=("$MIRNA_TE_GFF")
  annotations+=("$MIRNA_TE_GFF")
else
  echo "未提供 TE 注释：本步不检查 TE，不表示基因组无 TE。"
fi
for file in "${references[@]}"; do
  [[ "$file" = /* && -s "$file" ]] || { echo "参考需为存在且非空的绝对路径：$file" >&2; exit 1; }
done

if [[ -e "$OUT/genome.fa" || -L "$OUT/genome.fa" ]]; then
  [[ "$(readlink "$OUT/genome.fa")" == "$MIRNA_GENOME_FASTA" ]] || { echo "已有参考链接与配置不同，请使用独立新工程。" >&2; exit 1; }
else
  ln -s "$MIRNA_GENOME_FASTA" "$OUT/genome.fa"
fi
# 索引写在当前工程，原基因组文件不修改。
mirna_env mirna-core samtools faidx --fai-idx "$OUT/genome.fa.fai" "$OUT/genome.fa"

for gff in "${annotations[@]}"; do
  awk -F '\t' 'NR==FNR {chr[$1]=$2; next} /^#/ || NF==0 {next} NF!=9 || !($1 in chr) || $4<1 || $5<$4 || $5>chr[$1] {print FNR "\t" $1 "\t" $4 "\t" $5}' \
    "$OUT/genome.fa.fai" "$gff" > "$OUT/$(basename "$gff").issues.tsv"
done

sha256sum "${references[@]}" > "$OUT/reference_sha256.txt"

for report in "$OUT"/*.issues.tsv; do
  test ! -s "$report" || { echo "发现参考文件问题：$report" >&2; exit 1; }
done
echo "参考文件检查通过。"
