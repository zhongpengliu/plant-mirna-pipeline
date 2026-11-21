#!/usr/bin/env bash
# 只准备 PAREsnip2 输入；保留各降解 read 的真实次数和完整 5′→3′ 序列。
set -euo pipefail
source "$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)/../../../scripts/mirna_env.sh"
step_dir="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
mirna_env mirna-core python3 "$step_dir/prepare.py" "$@"
