#!/usr/bin/env bash
# 唯一入口：把 08 两条路线的既有差异结果分别关联到 09/03，不重新预测或统计。
set -euo pipefail
source "$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)/../../../scripts/mirna_env.sh"
step_dir="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
if [[ -e "$step_dir/results" || -L "$step_dir/results" ]]; then
    echo "已有结果目录，不覆盖：$step_dir/results" >&2
    exit 1
fi
mkdir -p "$step_dir/logs"
exec > >(tee -a "$step_dir/logs/run.log") 2>&1
mirna_env mirna-core python3 "$step_dir/link_targets.py"
