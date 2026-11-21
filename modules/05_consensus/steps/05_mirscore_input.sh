#!/usr/bin/env bash
# 05 第 05 步：准备 miRScore 输入（四软件评分输入，不是已确认的 miRNA）
set -euo pipefail
here="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)"   # 模块目录
source "$here/../../scripts/mirna_env.sh"
mirna_env mirna-core python3 "$here/lib/04_prepare_mirscore.py" --results-dir "$here/results_v3"
echo "模块 05 完成：$here/results_v3/mirscore_input；下一步运行模块 06，不要混用旧评分结果。"
