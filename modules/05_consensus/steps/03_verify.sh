#!/usr/bin/env bash
# 05 第 03 步：严格核验坐标（新 P2 双臂表已换算坐标，只核验、不再平移）
set -euo pipefail
here="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)"   # 模块目录
source "$here/../../scripts/mirna_env.sh"
mirna_env mirna-core python3 "$here/lib/02_verify_coordinates.py" --results-dir "$here/results_v3"
