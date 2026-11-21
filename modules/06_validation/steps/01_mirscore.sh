#!/usr/bin/env bash
# 01：用 05 的四软件输入和样本表中 clean FASTQ 评分。
# 原始结果写入 results/mirscore/；输入副本固定在 results/inputs/，不修改 05。
set -euo pipefail

here="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)"   # 模块目录（本文件在 steps/）
root="$(cd -- "$here/../.." && pwd)"
source "$root/scripts/project.sh"
input="$MIRNA_RUN_ROOT/modules/05_consensus/results_v3/mirscore_input"
results="$MIRNA_RUN_ROOT/modules/06_validation/results"

[[ ! -e "$results" ]] || { echo "已有结果，不覆盖：$results" >&2; exit 1; }
for file in hairpin.fa mature.fa id_map.tsv; do
  [[ -s "$input/$file" ]] || { echo "缺少 05 输入：$input/$file" >&2; exit 1; }
done
reads=()
metadata="$(mirna_env mirna-core python3 "$root/scripts/project.py" samples --format tsv)"
while IFS=$'\t' read -r sample group replicate fastq file code; do
  [[ "$sample" != sample || "$code" != code ]] || continue
  [[ -s "$file" ]] || { echo "缺少 clean FASTQ：$file" >&2; exit 1; }
  reads+=("$file")
done <<< "$metadata"

# 官方 0.3.7 使用 shell 命令，不能可靠处理含空白的项目路径。
[[ "$results" != *[[:space:]]* ]] || { echo "miRScore 结果路径不能含空白。" >&2; exit 1; }
mirna_env mirna-mirscore bash -c '
  for command in miRScore bowtie bowtie-build samtools RNAfold RNAplot cutadapt strucVis ps2pdf; do
    command -v "$command" >/dev/null || { echo "缺少依赖：$command" >&2; exit 1; }
  done'

mkdir -p "$results/inputs" "$results/logs"
cp "$input/hairpin.fa" "$input/mature.fa" "$input/id_map.tsv" "$results/inputs/"
printf 'sample\tlibrary\n' > "$results/inputs/sample_libraries.tsv"
reads=()
while IFS=$'\t' read -r sample group replicate fastq file code; do
  [[ "$sample" != sample || "$code" != code ]] || continue
  ln -s "$file" "$results/inputs/${code}_trimmed.fq.gz"
  reads+=("inputs/${code}_trimmed.fq.gz")
  printf '%s\t%s_trimmed_s\n' "$sample" "$code" >> "$results/inputs/sample_libraries.tsv"
done <<< "$metadata"
# 冻结小输入；不再次扫描大 FASTQ 做完整哈希。
cd "$results/inputs"
sha256sum hairpin.fa mature.fa id_map.tsv sample_libraries.tsv > SHA256SUMS
cd "$results"
mirna_env_list mirna-mirscore > logs/environment.txt

# 兼容官方的 ../input_file：启动位置是 results/，软件随后切到 mirscore/。
# 只有传给软件的参数相对当前固定目录；FASTQ 链接目标和结果路径都是绝对路径。
echo "01 评分：四软件输入来自 ${input}；${#reads[@]} 份文库分别保留。"
echo "官方输出：$results/mirscore"
mirna_env mirna-mirscore miRScore \
  -hairpin inputs/hairpin.fa -mature inputs/mature.fa -fastq "${reads[@]}" \
  -kingdom plant -threads "${MIRNA_THREADS:-12}" -out "$results/mirscore" \
  2>&1 | tee logs/01_run.log

[[ -s mirscore/miRScore_results.csv && -s mirscore/reads.csv ]] && \
  grep -q 'Run Completed!' logs/01_run.log || {
    echo "miRScore 未完整结束；保留现场，不进行代表选择。" >&2; exit 1;
  }
echo "01 评分完成；下一步：02_collect_scores.py。"
