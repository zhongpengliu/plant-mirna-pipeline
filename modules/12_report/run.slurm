#!/usr/bin/env bash
#SBATCH --job-name=mirna_12
#SBATCH --partition=Low
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --output=logs/%x.%j.out
#SBATCH --error=logs/%x.%j.err

set -e
ENTRY_DIR="${MIRNA_MODULE_DIR:-${SLURM_SUBMIT_DIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)}}"
source "$ENTRY_DIR/../../scripts/entry_guard.sh" "$ENTRY_DIR" "$@" || exit 2
set -eo pipefail
export PATH="/opt/gridview/slurm/bin:/usr/bin:/bin:$PATH"
export PYTHONDONTWRITEBYTECODE=1
[[ -n "${SLURM_JOB_ID:-}" ]] || { echo '12只允许通过Slurm运行'; exit 2; }
SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
MODULE_DIR="${SLURM_SUBMIT_DIR:-$SCRIPT_DIR}"
PREFLIGHT_PY="${PYTHON3_8:-python3.8}"
command -v "$PREFLIGHT_PY" >/dev/null || PREFLIGHT_PY=python3
eval "$("$PREFLIGHT_PY" "$MODULE_DIR/../../scripts/module_identity.py" export --module 12_report --module-dir "$MODULE_DIR" --submit-dir "${SLURM_SUBMIT_DIR:-}")"
[[ "$TREE_STATUS" == release_candidate ]] || { echo '拒绝在冻结正式版执行12'; exit 2; }
export MIRNA_RUN_CONTRACT="$MODULE_DIR/config/run_resources.env"
set -a; source "$MIRNA_RUN_CONTRACT"; set +a
source "$ROOT/scripts/module.sh" "$MODULE_DIR"
[[ "$MIRNA_MODULE" == 12_report ]] || { echo '标准模块身份不符'; exit 2; }
"$PREFLIGHT_PY" "$ROOT/scripts/run_config.py" preflight --root "$ROOT" --expect-threads "$MIRNA_RUN_THREADS" --expect-memory-gb "$MIRNA_RUN_MEMORY_GB" --submit-script "$MODULE_DIR/run.slurm"
mirna_env mirna-core python3 -m unittest discover -s "$MODULE_DIR/tests" -p 'test_*.py' -v
mirna_env mirna-core python3 "$MODULE_DIR/lib/collect.py" check --root "$ROOT"
run_module "$@"
mirna_env mirna-core python3 "$MODULE_DIR/lib/collect.py" validate --root "$ROOT"
echo "12 completed: $TREE_VERSION JOB=$SLURM_JOB_ID $(date '+%F %T %z')"

mirna_env mirna-core python3 "$ROOT/scripts/final_science_audit.py" --root "$ROOT" --output "$ROOT/docs/final_review/science_audit_job${SLURM_JOB_ID}.json"
