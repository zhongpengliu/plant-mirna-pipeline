#!/usr/bin/env bash
#SBATCH --job-name=mirna_release_review
#SBATCH --partition=Low
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=01:00:00
#SBATCH --output=logs/release_review.%j.out
#SBATCH --error=logs/release_review.%j.err
set -euo pipefail
R="${SLURM_SUBMIT_DIR:?submit through workflow.sh review}"
[[ -n "${SLURM_JOB_ID:-}" ]] || exit 2
PY="$(python3.8 -c 'import json,sys;print(json.load(open(sys.argv[1]))["python"])' "$R/config/release_review.json")"
BASE="$(python3.8 -c 'import json,sys;print(json.load(open(sys.argv[1]))["base_python"])' "$R/config/release_review.json")"
if [[ ! -x "$PY" ]]; then
 "$BASE" -m venv --system-site-packages "$R/tools/review-venv"
fi
"$PY" -m pip --isolated install --ignore-installed --no-index --find-links "$R/tools/review-wheels" --require-hashes -r "$R/requirements-test.lock"
"$PY" -m pip freeze > "$R/logs/review_environment.$SLURM_JOB_ID.txt"
exec "$PY" "$R/scripts/release_review.py" --root "$R"
