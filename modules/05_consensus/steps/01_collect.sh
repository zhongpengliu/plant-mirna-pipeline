#!/usr/bin/env bash
# 05 第 01 步：收集四软件候选（不改序列和坐标）
set -euo pipefail
here="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)"   # 模块目录
source "$here/../../scripts/mirna_env.sh"
mirna_env mirna-core python3 "$here/lib/01_collect_sources.py" --outdir "$here/results_v3"
