#!/usr/bin/env bash
set -euo pipefail
here="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)"
source "$here/../../scripts/project.sh"
mirna_env mirna-core python3 "$here/lib/collect.py" build --root "$MIRNA_RUN_ROOT"
