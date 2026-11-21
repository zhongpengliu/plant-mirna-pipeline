#!/usr/bin/env bash
# 目的：只整理 miRDeep-P2 已经通过植物规则的候选；不重新预测或筛选。
# 输入：libraries.tsv 指定文库的 *_filter_P_prediction（每行 8 列）。
# 输出：results/filtered_by_sample.tsv 和 results/filtered_unique.tsv。
set -euo pipefail
source "$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)/../../../scripts/mirna_env.sh"

cd "$(dirname "$0")/../../.."
OUT=modules/04_discovery/mirdp2/results
map="$(mirna_env mirna-core python3 modules/04_discovery/lib/discovery.py p2-files --run-dir "$OUT/run" \
  --libraries modules/04_discovery/mirdp2/inputs/libraries.tsv)"
files=(); samples=()
while IFS=$'\t' read -r sample file; do samples+=("$sample"); files+=("$file"); done <<< "$map"
for file in "${files[@]}"; do
  test -f "$file" || { echo "找不到结果文件：$file" >&2; exit 1; }
  awk -F '\t' 'NF != 8 {exit 1}' "$file" || { echo "文件不是预期的 8 列格式：$file" >&2; exit 1; }
done

test ! -e "$OUT/filtered_by_sample.tsv" || { echo "已有 filtered_by_sample.tsv；不覆盖" >&2; exit 1; }
test ! -e "$OUT/filtered_unique.tsv" || { echo "已有 filtered_unique.tsv；不覆盖" >&2; exit 1; }

# 保留每条候选原来的 8 列，并在最前面增加样本名。
{
  printf 'sample\tchr\tstrand\tmature_id\tprecursor_id\tmature_pos\tprecursor_pos\tmature_seq\tprecursor_seq\n'
  for i in "${!files[@]}"; do
    file="${files[$i]}"
    sample="${samples[$i]}"
    awk -F '\t' -v OFS='\t' -v sample="$sample" '{print sample, $0}' "$file"
  done
} > "$OUT/filtered_by_sample.tsv"

# 同染色体、同链、成熟体坐标及序列完全相同，才算跨样本同一候选。
# 前体信息仍保留在上面的逐样本表；这里不做 isomiR 合并或额外生物学筛选。
{
  printf 'chr\tstrand\tmature_pos\tmature_seq\tn_samples\tsamples\n'
  awk -F '\t' -v OFS='\t' '
    NR == 1 {next}
    {
      key = $2 SUBSEP $3 SUBSEP $6 SUBSEP $8
      if (!(key in n)) {chr[key]=$2; strand[key]=$3; pos[key]=$6; seq[key]=$8}
      id = key SUBSEP $1
      if (!(id in seen)) {
        seen[id]=1; n[key]++
        samples[key] = samples[key] ? samples[key] "," $1 : $1
      }
    }
    END {for (key in n) print chr[key], strand[key], pos[key], seq[key], n[key], samples[key]}
  ' "$OUT/filtered_by_sample.tsv" | sort -t $'\t' -k1,1 -k2,2 -k3,3 -k4,4
} > "$OUT/filtered_unique.tsv"

echo "整理完成：$OUT/filtered_by_sample.tsv 和 $OUT/filtered_unique.tsv"
