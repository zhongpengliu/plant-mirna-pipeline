#!/usr/bin/env bash
# 本路线：07/02官方count → DESeq2 → VST图 + 案例式RPM图。
set -euo pipefail
here="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)"   # 模块目录（本文件在 steps/）
module="$here"
source "$module/../../scripts/project.sh"
results="$MIRNA_RUN_ROOT/modules/08_differential_expression/from_02/results"
mkdir -p "$results/../logs"
exec > >(tee "$results/../logs/run.log") 2>&1
mirna_env mirna-core python3 "$module/lib/01_prepare.py" --route from_02
mirna_env mirna-rstats Rscript "$module/lib/02_deseq2.R" "$results"
mirna_env mirna-rstats Rscript "$module/lib/03_plot.R" "$results"
echo "02官方计数路线完成：$results"
