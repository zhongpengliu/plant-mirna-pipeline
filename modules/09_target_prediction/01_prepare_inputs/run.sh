#!/usr/bin/env bash
# 第 01 步：准备全部成熟序列和剪接转录本，供五款预测软件共用。
# 可从任意目录运行；本步 results/sequences/ 放序列，results/tables/ 放对应表。
# 后续预测和整合分别使用自己的结果目录，不写入本步 results/。
# 06/07 与集合 A 路径来自可配置只读上游契约，并核验内容哈希。
set -euo pipefail

step_dir="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
project_dir="$(cd -- "$step_dir/../../.." && pwd)"
source "$project_dir/scripts/project.sh"
export MIRNA_THREADS="${MIRNA_JOB_THREADS:-16}"

eval "$(mirna_env mirna-core python3 "$step_dir/../lib/current_inputs.py" export --root "$project_dir" --module-dir "$step_dir/..")"

results_dir="$step_dir/results"
logs_dir="$step_dir/logs"
if [[ -e "$results_dir" || -L "$results_dir" ]] || ! mkdir -- "$logs_dir"; then
  echo "09/01 输出目录已存在或无法创建：$results_dir 或 $logs_dir。请先保留旧输出。" >&2
  exit 1
fi
staging="$(mktemp -d "$logs_dir/.results.XXXXXX")"
exec > >(tee "$logs_dir/run.log") 2>&1

# 沿用已核验的 07 序列编号与全部表达单位，后续才能直接关联 08 的差异结果。
mirna_env mirna-core python3 "$step_dir/prepare_mature.py" \
  --quant-dir "$QUANTIFICATION_DIR" \
  --validation-dir "$VALIDATION_DIR" \
  --outdir "$staging"

# 已知 miRNA 注释（与 06b 同一参考库与判定规则，scripts/mirna_reference.py）；缺库即停止并提示运行 06b 的 setup.sh。
mirna_env mirna-core python3 "$project_dir/scripts/mirna_reference.py" annotate \
  --fasta "$staging/sequences/mature.fa" --out "$staging/tables/mature_homology.tsv"

# gffread 已包含在 mirna-core；按 GFF3 的外显子/CDS/UTR 注释剪接。
mirna_env mirna-core python3 "$step_dir/prepare_transcripts.py" \
  --genome "$MIRNA_GENOME_FASTA" --gff "$MIRNA_GENE_GFF3" \
  --outdir "$staging" --logdir "$logs_dir"


# 全量 07/06 核对已通过；按契约裁成集合 A 的主集序列。
mirna_env mirna-core python3 "$step_dir/filter_to_set.py" \
  --staging "$staging" \
  --members "$SETA_MEMBERS" \
  --features "$SETA_FEATURES" \
  --expected-n "$EXPECTED_MATURE_SEQUENCES"
# 两份序列和对应表均已写完，再将整个目录发布给下游。
mv -T -- "$staging" "$results_dir"
echo "独立 09/01（${EXPECTED_MATURE_SEQUENCES} 条主集）输入准备完成：$results_dir"
echo "五款预测软件将共用 $results_dir/sequences/ 中的 mature.fa 和 transcripts.fa。"
echo "对应表在 results/tables/；差异筛选在预测后进行，后续步骤不写入本目录。"
