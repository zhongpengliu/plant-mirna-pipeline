#!/usr/bin/env bash
#SBATCH --job-name=mirna_11
#SBATCH --partition=Low
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=1-00:00:00
#SBATCH --output=logs/%x.%j.out
#SBATCH --error=logs/%x.%j.err

set -e
ENTRY_DIR="${MIRNA_MODULE_DIR:-${SLURM_SUBMIT_DIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)}}"
source "$ENTRY_DIR/../../scripts/entry_guard.sh" "$ENTRY_DIR" "$@" || exit 2
# 本树 11 的唯一入口。只读复用已验收 09 主集（157 条，04 仅 from_03）。
# 已整合版本身份核验、资源契约与输入哈希核验。
# 不写入 v2.2.0 官方 11，也不写入已冻结正式版 v2.3.0；不启动 12。
# 入口按本树 config/mainline.json 的声明版本核验，目录名与契约一致即可运行。
set -eo pipefail
export PATH="/opt/gridview/slurm/bin:/usr/bin:/bin:$PATH"
SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
if [[ -n "${SLURM_SUBMIT_DIR:-}" && -f "${SLURM_SUBMIT_DIR}/run.slurm" ]]; then
  MODULE_DIR="$SLURM_SUBMIT_DIR"
else
  MODULE_DIR="$SCRIPT_DIR"
fi
PREFLIGHT_PY="${PYTHON3_8:-python3.8}"
command -v "$PREFLIGHT_PY" >/dev/null || PREFLIGHT_PY=python3
eval "$("$PREFLIGHT_PY" "$MODULE_DIR/../../scripts/module_identity.py" export --module 11_enrichment_validation --module-dir "$MODULE_DIR" --submit-dir "${SLURM_SUBMIT_DIR:-}")"
OFFICIAL_11="$("$PREFLIGHT_PY" -c 'import json,sys;print(json.load(open(sys.argv[1]))["upstream_accepted_root"])' "$ROOT/config/mainline.json")/modules/11_enrichment_validation"
FROZEN_11="$("$PREFLIGHT_PY" -c 'import json,sys;print(json.load(open(sys.argv[1]))["accepted_10_tree"])' "$ROOT/config/mainline.json")/modules/11_enrichment_validation"
if [[ "$MODULE_DIR" == "$OFFICIAL_11" || "$MODULE_DIR" == "$FROZEN_11" ]]; then
  echo "拒绝在官方 11 或已冻结 v2.3.0 中启动本入口：$MODULE_DIR" >&2
  exit 2
fi
if [[ "$ROOT" == "${OFFICIAL_11%/modules/11_enrichment_validation}" || "$ROOT" == "${FROZEN_11%/modules/11_enrichment_validation}" ]]; then
  echo "拒绝在官方或已冻结正式树中运行本候选 11：$ROOT" >&2
  exit 2
fi
export MIRNA_RUN_CONTRACT="$MODULE_DIR/config/run_resources.env"
set -a
# shellcheck source=/dev/null
source "$MIRNA_RUN_CONTRACT"
set +a
source "$ROOT/scripts/module.sh" "$MODULE_DIR" || { echo "无法载入本树 11 模块（$TREE_VERSION）" >&2; exit 2; }
if [[ "$MIRNA_MODULE" != "11_enrichment_validation" ]]; then
  echo "模块名不是标准 11：$MIRNA_MODULE" >&2
  exit 2
fi
if [[ "$MIRNA_THREADS" != "$MIRNA_RUN_THREADS" || "$MIRNA_MEMORY_GB" != "$MIRNA_RUN_MEMORY_GB" ]]; then
  echo "source project.sh 后的有效资源与运行覆盖不一致：THREADS=$MIRNA_THREADS MEMORY=$MIRNA_MEMORY_GB RUN=$MIRNA_RUN_THREADS/$MIRNA_RUN_MEMORY_GB" >&2
  exit 2
fi
"$PREFLIGHT_PY" "$ROOT/scripts/run_config.py" preflight \
  --root "$ROOT" \
  --expect-threads "$MIRNA_RUN_THREADS" \
  --expect-memory-gb "$MIRNA_RUN_MEMORY_GB" \
  --submit-script "$MODULE_DIR/run.slurm"
"$PREFLIGHT_PY" "$MODULE_DIR/lib/current_inputs.py" check --module-dir "$MODULE_DIR" --root "$ROOT"
echo "$TREE_VERSION 11 开始：模块=$MIRNA_MODULE 状态=$TREE_STATUS 主机=$(hostname) 时间=$(date '+%F %T %z')"
run_module "$@"
echo "$TREE_VERSION 11 作业包装结束：时间=$(date '+%F %T %z')"
