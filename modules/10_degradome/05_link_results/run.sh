#!/usr/bin/env bash
# 关联当前 09 预测与 from_03 差异结果；不重新预测或重新做差异检验。
set -euo pipefail
source "$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)/../../../scripts/mirna_env.sh"
step_dir="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
mirna_env mirna-core python3 "$step_dir/link_results.py" "$@"
