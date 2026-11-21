#!/usr/bin/env bash
# 唯一入口：标准化五路预测 → 精确位点与转录本组合汇总；不重跑任何预测软件。
set -euo pipefail
source "$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)/../../../scripts/mirna_env.sh"
step_dir="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
if [[ -e "$step_dir/logs" || -L "$step_dir/logs" ]] || ! mkdir -- "$step_dir/results"; then
    echo "09/03 输出目录已存在或无法创建：$step_dir/results 或 $step_dir/logs。请先保留旧输出。" >&2
    exit 1
fi
mkdir -- "$step_dir/logs"
exec > >(tee "$step_dir/logs/run.log") 2>&1
mirna_env mirna-core python3 "$step_dir/01_normalize.py"
mirna_env mirna-core python3 "$step_dir/02_merge.py"
touch "$step_dir/results/complete.done"
echo "09/03 完成：$step_dir/results/final；差异 miRNA 关联尚未执行。"
