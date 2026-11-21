#!/usr/bin/env bash
#SBATCH --job-name=mirna_06_coverage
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
set -euo pipefail
export PYTHONDONTWRITEBYTECODE=1
[[ "${1:-}" == --coverage-only && "$#" == 1 ]] || { echo '只允许 --coverage-only；已验收评分只读，不重跑'; exit 2; }
[[ -n "${SLURM_JOB_ID:-}" ]] || { echo '真实数据只允许Slurm'; exit 2; }
D="${SLURM_SUBMIT_DIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)}"
eval "$(python3.8 "$D/../../scripts/module_identity.py" export --module 06_validation --module-dir "$D" --submit-dir "$D")"
[[ "$TREE_STATUS" == release_candidate ]] || { echo '拒绝冻结树'; exit 2; }
export MIRNA_RUN_CONTRACT="$D/config/coverage_resources.env"
set -a; source "$MIRNA_RUN_CONTRACT"; set +a
python3.8 "$ROOT/scripts/run_config.py" preflight --root "$ROOT" --expect-threads "$MIRNA_RUN_THREADS" --expect-memory-gb "$MIRNA_RUN_MEMORY_GB" --submit-script "$D/run.slurm"
PY="$(python3.8 -c 'import json,sys;print(json.load(open(sys.argv[1]))["tools"]["python"])' "$D/config/coverage_inputs.json")"
"$PY" -m unittest discover -s "$D/tests" -p test_coverage.py -v 2>&1 | tee "$D/logs/coverage.tests.$SLURM_JOB_ID.txt"
"$PY" "$D/lib/restore_coverage.py" --root "$ROOT"
mkdir -p "$ROOT/state/pipeline"
printf '%s\n' "$SLURM_JOB_ID" > "$ROOT/state/pipeline/06_validation.coverage.complete.done"
