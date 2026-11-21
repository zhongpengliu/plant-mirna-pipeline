#!/usr/bin/env bash
# 07 第 03 步：去除重复计数，得到成熟体计数
set -euo pipefail
here="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)"   # 模块目录
source "$here/../../scripts/project.sh"
mirna_env mirna-core python3 "$here/lib/03_count_mature.py"
