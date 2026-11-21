#!/usr/bin/env bash
# 03b 统一污染过滤（改进 H1）：在 05/01 收集四软件候选之后、共识归并/评分之前运行。
# 输入：modules/05_consensus/results_v3/01_sources.tsv；参考：MIRNA_RFAM_FASTA、MIRNA_TE_GFF。
# 输出：modules/03b_contamination/results/{contamination_flags.tsv,CONTAMINATION_SUMMARY.txt,complete.done}
set -euo pipefail
here="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)"   # 模块目录（本文件在 steps/）
source "$here/../../scripts/project.sh"
sources="${1:-$MIRNA_RUN_ROOT/modules/05_consensus/results_v3/01_sources.tsv}"
mkdir -p "$here/logs" "$here/results"
exec > >(tee "$here/logs/run.log") 2>&1
rm -f -- "$here/results/complete.done"
[[ -n "${MIRNA_TE_GFF:-}" ]] || echo "WARNING: MIRNA_TE_GFF 为空——TE 过滤跳过，并写入 CONTAMINATION_SUMMARY.txt。" >&2
mirna_env mirna-core python3 "$here/lib/flag_contamination.py" --sources "$sources" --outdir "$here/results"
touch "$here/results/complete.done"
