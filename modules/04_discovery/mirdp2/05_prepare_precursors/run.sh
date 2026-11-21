#!/usr/bin/env bash
# P2 原预测导出：恢复双臂 → 核对原前体 → 跨文库精确去重。
# 此处不补侧翼；唯一的 10 nt 准备步骤在 05_consensus/lib/04_prepare_mirscore.py。
set -euo pipefail
module_dir="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
source "$module_dir/../../lib/discovery.sh"
require_discovery_genome
runner=(mirna_env mirna-core python3)
# 本服务器已诊断引擎模式；原报告坐标与换算量均保留。
"${runner[@]}" "$module_dir/01_export_arms.py" --coordinate-mode mirdp2-v1.1.4
"${runner[@]}" "$module_dir/02_verify_precursors.py" --genome "$root/modules/03_reference/results/genome.fa"
"${runner[@]}" "$module_dir/03_deduplicate.py"
