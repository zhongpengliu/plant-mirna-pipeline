#!/usr/bin/env bash
# 五款软件共用的路径和日志；不预测、不安装，也不改变任何评分规则。
# 调用脚本先指定 tool_dir，再 source 本文件。
set -euo pipefail
step_dir="$(cd -- "$tool_dir/.." && pwd)"
project_dir="$(cd -- "$step_dir/../../.." && pwd)"
source "$project_dir/scripts/project.sh"
export MIRNA_THREADS="${MIRNA_JOB_THREADS:-16}"
input_dir="$step_dir/inputs/sequences"
results_dir="$tool_dir/results"
threads="${MIRNA_THREADS:-12}"
[[ "$threads" =~ ^[1-9][0-9]*$ ]] || { echo "MIRNA_THREADS 必须是正整数。" >&2; exit 1; }
for file in "$input_dir/mature.fa" "$input_dir/transcripts.fa" "$step_dir/inputs/id_map.tsv" "$step_dir/inputs/SUMMARY.tsv"; do
    [[ -s "$file" ]] || { echo "请先运行 02_predict/run.sh 准备输入：$file" >&2; exit 1; }
done
# 先占用结果目录。同一软件的另一份运行会停止，已有结果和日志也会保留。
if [[ -e "$tool_dir/logs" || -L "$tool_dir/logs" ]] || ! mkdir -- "$results_dir"; then
    echo "本路输出目录已存在或无法创建：$results_dir 或 $tool_dir/logs。请先保留旧输出。" >&2
    exit 1
fi
mkdir -- "$tool_dir/logs"
mkdir -p -- "$tool_dir/work"
# 每次使用新的工具工作目录，避免旧参考索引/分片被软件自动复用。
work_dir="$(mktemp -d "$tool_dir/work/run.XXXXXX")"
exec > >(tee "$tool_dir/logs/run.log") 2>&1
trap 'echo "本路预测未完成；保留日志和现场，不要将残留输出作为完整结果。" >&2' ERR
echo "输入版本（SHA256）："
sha256sum "$input_dir/mature.fa" "$input_dir/transcripts.fa" "$step_dir/inputs/id_map.tsv"
cd -- "$work_dir"
# set -x 将实际命令及参数写入本路日志，方便定位错误与复现。
set -x
