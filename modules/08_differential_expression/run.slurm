#!/usr/bin/env bash
#SBATCH --job-name=mirna_08
#SBATCH --partition=Low
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --output=logs/%x.%j.out
#SBATCH --error=logs/%x.%j.err

set -e
ENTRY_DIR="${MIRNA_MODULE_DIR:-${SLURM_SUBMIT_DIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)}}"
source "$ENTRY_DIR/../../scripts/entry_guard.sh" "$ENTRY_DIR" "$@" || exit 2
# 本树 08 唯一入口：主集合 A（from_03，157 条纯 Tier1/2）。
# 使用已整合的唯一主线逻辑（build_08_sets + 模块内 DESeq2 脚本）。
# 不写入 v2.2.0 官方 08，不覆盖已验收的 references/_08_tier_filter_20261119。
# 入口按本树 config/mainline.json 的声明版本核验，正式版目录名与契约一致即可运行。
# 本脚本不会被本次发布准备自动提交。
set -euo pipefail
export PATH="/opt/gridview/slurm/bin:/usr/bin:/bin:$PATH"
SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
if [[ -n "${SLURM_SUBMIT_DIR:-}" && -f "${SLURM_SUBMIT_DIR}/run.slurm" ]]; then
  MODULE_DIR="$SLURM_SUBMIT_DIR"
else
  MODULE_DIR="$SCRIPT_DIR"
fi
PREFLIGHT_PY="${PYTHON3_8:-python3.8}"
command -v "$PREFLIGHT_PY" >/dev/null || PREFLIGHT_PY=python3
eval "$("$PREFLIGHT_PY" "$MODULE_DIR/../../scripts/module_identity.py" export --module 08_differential_expression --module-dir "$MODULE_DIR" --submit-dir "${SLURM_SUBMIT_DIR:-}")"
UPSTREAM="$("$PREFLIGHT_PY" -c 'import json,sys;print(json.load(open(sys.argv[1]))["upstream_accepted_root"])' "$ROOT/config/mainline.json")"
official_guard() {
  local p
  for p in from_02 from_03; do
    if [[ -e "$UPSTREAM/modules/08_differential_expression/$p/results" ]]; then
      echo "拒绝继续：检测到旧树官方 08 输出 $UPSTREAM/modules/08_differential_expression/$p/results" >&2
      exit 3
    fi
  done
  case "${1:-}" in
    "$UPSTREAM"/*)
      echo "拒绝写入已验收/旧树路径：$1" >&2
      exit 3
      ;;
  esac
}
# shellcheck source=/dev/null
source "$MODULE_DIR/config/main_set.env"
MAIN_SET="${MAIN_SET:-A_from03_pure_tier12}"
ROUTES="${ROUTES:-from_03}"
mkdir -p "$MODULE_DIR/logs"
official_guard
source "$ROOT/scripts/project.sh"
cd -- "$MODULE_DIR"
echo "==== [$(date '+%F %T %z')] $TREE_VERSION 08 开始  MAIN_SET=$MAIN_SET ROUTES=$ROUTES JOB=${SLURM_JOB_ID:-} ===="

MANIFEST="$MODULE_DIR/config/set_manifest.tsv"
if [[ ! -s "$MANIFEST" ]]; then
  echo "缺少集合清单：$MANIFEST" >&2
  exit 2
fi

while IFS=$'\t' read -r set_id role route n_features description quantification_dir results_dir; do
  [[ $set_id == set_id ]] && continue
  [[ $set_id == "$MAIN_SET" ]] || continue
  [[ $route == "$ROUTES" ]] || { echo "主集合路线 $route 与 ROUTES=$ROUTES 不一致" >&2; exit 2; }
  official_guard "$results_dir"
  official_guard "$quantification_dir"
  echo "==== [$(date '+%F %T %z')] $set_id  role=$role route=$route n=$n_features ===="
  if [[ -e $results_dir ]]; then
    if [[ -s $results_dir/inputs/counts.tsv && -s $results_dir/inputs/rpm_denominators.tsv && -s $results_dir/differential/summary.tsv && -s $results_dir/PLOT_NOTES.txt ]]; then
      echo "本树已有完整结果，跳过：$results_dir"
      official_guard "$results_dir"
      continue
    fi
    echo "已有不完整结果，拒绝覆盖：$results_dir" >&2
    exit 4
  fi
  official_guard "$results_dir"
  mirna_env mirna-core python3 "$MODULE_DIR/lib/01_prepare.py" --route "$route" \
    --quantification-dir "$quantification_dir" --outdir "$results_dir/inputs"
  mirna_env mirna-rstats Rscript "$MODULE_DIR/lib/02_deseq2.R" "$results_dir"
  mirna_env mirna-rstats Rscript "$MODULE_DIR/lib/03_plot.R" "$results_dir"
  official_guard "$results_dir"
  echo "完成 $set_id -> $results_dir"
done < "$MANIFEST"

date "+%F %T %z" > "$MODULE_DIR/state/08_main_set.complete" 2>/dev/null || {
  mkdir -p "$MODULE_DIR/state"
  date "+%F %T %z" > "$MODULE_DIR/state/08_main_set.complete"
}
echo "==== [$(date '+%F %T %z')] 主集合完成；未写入 v2.2.0 官方 08 或已验收 _08 目录 ===="
