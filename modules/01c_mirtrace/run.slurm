#!/usr/bin/env bash
#SBATCH --job-name=mirna_01c_lineage
#SBATCH --partition=Low
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=04:00:00
#SBATCH --output=logs/%x.%j.out
#SBATCH --error=logs/%x.%j.err

set -e
ENTRY_DIR="${MIRNA_MODULE_DIR:-${SLURM_SUBMIT_DIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)}}"
source "$ENTRY_DIR/../../scripts/entry_guard.sh" "$ENTRY_DIR" "$@" || exit 2
set -euo pipefail
export PYTHONDONTWRITEBYTECODE=1
case "${1:-}" in --lineage-preflight) MODE=preflight;; --lineage-evidence) MODE=evidence;; --lineage-accept) MODE=accept;; *) echo '只接受 --lineage-preflight/evidence/accept；本候选不重跑旧01c覆盖原始QC'; exit 2;; esac
[[ $# == 1 && -n "${SLURM_JOB_ID:-}" ]] || { echo '要求标准Slurm单一模式'; exit 2; }
D="${SLURM_SUBMIT_DIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)}"
eval "$(python3.8 "$D/../../scripts/module_identity.py" export --module 01c_mirtrace --module-dir "$D" --submit-dir "$D")"
[[ "$TREE_STATUS" == release_candidate ]] || { echo '拒绝冻结树'; exit 2; }
export MIRNA_RUN_CONTRACT="$D/config/lineage_resources.env"
set -a; source "$MIRNA_RUN_CONTRACT"; set +a
python3.8 "$ROOT/scripts/run_config.py" preflight --root "$ROOT" --expect-threads "$MIRNA_RUN_THREADS" --expect-memory-gb "$MIRNA_RUN_MEMORY_GB" --submit-script "$D/run.slurm"
CFG="$D/config/lineage_inputs.json"
PY="$(python3.8 -c 'import json,sys;print(json.load(open(sys.argv[1]))["tools"]["python"])' "$CFG")"
export LINEAGE_TEST_CONFIG="$CFG"
export PATH="$(python3.8 -c 'import json,sys,os;print(os.path.dirname(json.load(open(sys.argv[1]))["tools"]["bowtie"]))' "$CFG"):$PATH"
mkdir -p "$ROOT/work/lineage-tests" "$D/results/lineage_forward"
export TMPDIR="$ROOT/work/lineage-tests"
if [[ "$MODE" == preflight ]]; then
 "$PY" -m unittest discover -s "$D/tests" -p test_lineage.py -v 2>&1 | tee "$D/logs/lineage.tests.$SLURM_JOB_ID.txt"
 "$PY" "$D/lib/lineage_versions.py" "$CFG" "$D/results/lineage_forward/tool_versions.json"
fi
"$PY" "$D/lib/lineage_audit.py" "$MODE" --root "$ROOT"
mkdir -p "$ROOT/state/pipeline"
printf '%s\n' "$SLURM_JOB_ID" > "$ROOT/state/pipeline/01c_mirtrace.lineage_$MODE.complete.done"
echo "Lineage $MODE finished JOB=$SLURM_JOB_ID $(date '+%F %T %z'); current not changed"
