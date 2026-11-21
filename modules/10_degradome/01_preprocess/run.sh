#!/usr/bin/env bash
# 原始 FastQC → 读取接头证据 → fastp → 清洁 FastQC；不安装软件，不运行 PAREsnip2。
set -euo pipefail
source "$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)/../../../scripts/mirna_env.sh"
step_dir="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
mirna_env mirna-qc python3 "$step_dir/run_fastp.py" "$@"
