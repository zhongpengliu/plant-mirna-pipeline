#!/usr/bin/env bash
# 06 第 03 步：导出最终结果表
set -euo pipefail
here="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)"   # 模块目录
source "$here/../../scripts/project.sh"
mirna_env mirna-core python3 "$here/lib/03_export_results.py"
