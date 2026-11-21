#!/usr/bin/env bash
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
exec "${PYTHON3_8:-python3.8}" "$HERE/scripts/workflow.py" "$@"
