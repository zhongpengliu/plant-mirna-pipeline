#!/usr/bin/env bash
# 11 最小富集（改进 H6）：先核验 09 输入契约，再按基因去重 foreground/universe；
# 有 MIRNA_TERM2GENE 时做超几何 + BH。只处理契约允许的 from_03 比较。
set -euo pipefail
here="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)"   # 模块目录（本文件在 steps/）
source "$here/../../scripts/project.sh"
mkdir -p "$here/logs"
exec > >(tee "$here/logs/run.log") 2>&1
mirna_env mirna-core python3 "$here/lib/current_inputs.py" check --module-dir "$here" --root "$MIRNA_RUN_ROOT"
MIRNA_TERM2GENE="" mirna_env mirna-core python3 "$here/lib/enrich.py" --module-dir "$here" --root "$MIRNA_RUN_ROOT" "$@"
