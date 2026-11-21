#!/usr/bin/env bash
#SBATCH --job-name=mirna_09
#SBATCH --partition=Low
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=96G
#SBATCH --time=5-00:00:00
#SBATCH --output=logs/%x.%j.out
#SBATCH --error=logs/%x.%j.err

set -e
ENTRY_DIR="${MIRNA_MODULE_DIR:-${SLURM_SUBMIT_DIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)}}"
source "$ENTRY_DIR/../../scripts/entry_guard.sh" "$ENTRY_DIR" "$@" || exit 2
# 本树 09 的唯一入口：已整合的唯一主线（集合 A，157 条，04 仅 from_03）。
# 不写入 v2.2.0/modules/09_target_prediction。不改旧树 config/project.env。
# 入口按本树 config/mainline.json 的声明版本核验，正式版目录名与契约一致即可运行。
# 资源以运行覆盖为准，必须与本脚本 #SBATCH 一致。本脚本不会被本次发布准备自动提交。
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
eval "$("$PREFLIGHT_PY" "$MODULE_DIR/../../scripts/module_identity.py" export --module 09_target_prediction --module-dir "$MODULE_DIR" --submit-dir "${SLURM_SUBMIT_DIR:-}")"
UPSTREAM_OFFICIAL="$("$PREFLIGHT_PY" -c 'import json,sys;print(json.load(open(sys.argv[1]))["upstream_accepted_root"])' "$ROOT/config/mainline.json")/modules/09_target_prediction"
if [[ -e "$UPSTREAM_OFFICIAL/01_prepare_inputs/results" || -e "$UPSTREAM_OFFICIAL/03_integrate/results" || -e "$UPSTREAM_OFFICIAL/04_filter_differential/results" ]]; then
  echo "旧树官方 09 结果目录已存在，停止以免混淆：$UPSTREAM_OFFICIAL" >&2
  exit 2
fi
if [[ -d "${UPSTREAM_OFFICIAL%/modules/09_target_prediction}/state/09_target_prediction" ]]; then
  echo "旧树官方 09 状态目录已存在，停止" >&2
  exit 2
fi
export MIRNA_RUN_CONTRACT="${MIRNA_RUN_CONTRACT:-$MODULE_DIR/config/run_resources.env}"
if [[ -f "$MIRNA_RUN_CONTRACT" ]]; then
  set -a
  # shellcheck source=/dev/null
  source "$MIRNA_RUN_CONTRACT"
  set +a
fi
source "$ROOT/scripts/module.sh" "$MODULE_DIR" || { echo "无法载入本树 09 模块（$TREE_VERSION）" >&2; exit 2; }
if [[ "$MIRNA_MODULE" != "09_target_prediction" ]]; then
  echo "模块名不是标准 09：$MIRNA_MODULE" >&2
  exit 2
fi
if [[ -n "${MIRNA_RUN_THREADS:-}" && ( "$MIRNA_THREADS" != "$MIRNA_RUN_THREADS" || "$MIRNA_MEMORY_GB" != "$MIRNA_RUN_MEMORY_GB" ) ]]; then
  echo "source 后的有效资源与运行覆盖不一致：THREADS=$MIRNA_THREADS MEMORY=$MIRNA_MEMORY_GB RUN=$MIRNA_RUN_THREADS/$MIRNA_RUN_MEMORY_GB" >&2
  exit 2
fi
echo "$TREE_VERSION 09 开始：模块=$MIRNA_MODULE 线程=$MIRNA_THREADS 主机=$(hostname) 时间=$(date '+%F %T %z')"
run_module "$@"
echo "$TREE_VERSION 09 作业包装结束：时间=$(date '+%F %T %z')"
