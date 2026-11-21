#!/usr/bin/env bash
# 06 第 02 步：汇总 miRScore 评分
set -euo pipefail
here="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)"   # 模块目录
source "$here/../../scripts/project.sh"
mirna_env mirna-core python3 "$here/lib/02_collect_scores.py"
