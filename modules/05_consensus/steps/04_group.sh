#!/usr/bin/env bash
# 05 第 04 步：归并位点
set -euo pipefail
here="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)"   # 模块目录
source "$here/../../scripts/mirna_env.sh"
mirna_env mirna-core python3 "$here/lib/03_group_loci.py" --results-dir "$here/results_v3"
