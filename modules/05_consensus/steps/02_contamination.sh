#!/usr/bin/env bash
# 05 第 02 步：共识前对全部候选统一标记 Rfam/TE 污染（只标记，不删除；改进 H1）。
# 缺 Rfam FASTA 时明确失败；确需跳过在 config.sh 设 MIRNA_SKIP_CONTAMINATION=1（写入日志警告）。
set -euo pipefail
here="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)"   # 模块目录
if [[ "${MIRNA_SKIP_CONTAMINATION:-0}" == 1 ]]; then
    echo "WARNING: 已跳过 03b 污染过滤；下游 Tier1 无法确认非污染。" >&2
else
    bash "$here/../03b_contamination/steps/01_flag.sh" "$here/results_v3/01_sources.tsv"
fi
