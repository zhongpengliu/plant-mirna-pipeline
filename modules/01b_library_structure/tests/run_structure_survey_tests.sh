#!/usr/bin/env bash
set -euo pipefail
here="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
PY="${PYTHON3_8:-python3.8}"
command -v "$PY" >/dev/null || PY=python3
"$PY" -m unittest discover -s "$here" -p 'test_structure_survey.py' -v
