#!/usr/bin/env bash
# 第04步：读取官方 CSV，恢复原编号，整理切割支持并绘制真实降解峰谱。
set -euo pipefail
source "$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)/../../../scripts/mirna_env.sh"
step_dir="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
mirna_env mirna-degradome python3 "$step_dir/collect.py" "$@"
