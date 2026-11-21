#!/usr/bin/env bash
set -euo pipefail
here="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)"
source "$here/../../scripts/project.sh"
# This stage is computation: reject execution outside a Slurm allocation.
[[ -n "${SLURM_JOB_ID:-}" ]] || { echo 'Scientific completion requires Slurm' >&2; exit 2; }
mirna_env mirna-core python3 "$here/lib/scientific_completion.py"
