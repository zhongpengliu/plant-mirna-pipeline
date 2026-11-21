#!/usr/bin/env bash
# 07 第 01 步：固定前体、双臂和带文库标签的无冗余 reads
set -euo pipefail
here="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)"   # 模块目录
source "$here/../../scripts/project.sh"
mirna_env mirna-core python3 "$here/lib/01_prepare.py"
