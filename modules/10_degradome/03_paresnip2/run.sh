#!/usr/bin/env bash
# 三份降解库分别评分；不安装软件，不混合文库，不改变读段5′端。
set -euo pipefail
source "$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)/../../../scripts/mirna_env.sh"
step_dir="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
mirna_env mirna-degradome python3 "$step_dir/run_paresnip2.py" "$@"
