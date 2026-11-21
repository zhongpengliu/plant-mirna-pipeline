#!/usr/bin/env bash
# 06b 同源分级（miRBase / PmiREN，改进 H2/M1）：06 完成后运行；07 可读取 tier 选择定量集合。
set -euo pipefail
here="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)"   # 模块目录（本文件在 steps/）
source "$here/../../scripts/project.sh"
mkdir -p "$here/logs"
exec > >(tee "$here/logs/run.log") 2>&1
reps="$MIRNA_RUN_ROOT/modules/06_validation/results/final/representatives.tsv"
contam="$MIRNA_RUN_ROOT/modules/03b_contamination/results/contamination_flags.tsv"
mirna_env mirna-core python3 "$here/lib/annotate.py" --representatives "$reps" \
    --contamination "$contam" --outdir "$here/results"
