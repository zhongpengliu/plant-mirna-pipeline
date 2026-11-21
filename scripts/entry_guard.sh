#!/usr/bin/env bash
# Shared identity/resource/frozen gate for every standard numbered entry.
ENTRY_DIR="$1"; shift
ENTRY_PY="${PYTHON3_8:-python3.8}"; command -v "$ENTRY_PY" >/dev/null || ENTRY_PY=python3
ENTRY_EXPORTS="$("$ENTRY_PY" "$ENTRY_DIR/../../scripts/entry_gate.py" --module-dir "$ENTRY_DIR" --mode="${1:-}" )" || return 2
eval "$ENTRY_EXPORTS"
if [[ "${1:-}" != --list ]]; then
 "$ENTRY_PY" "$ENTRY_DIR/../../scripts/run_config.py" preflight --root "$MIRNA_RUN_ROOT" --expect-threads "$MIRNA_RUN_THREADS" --expect-memory-gb "$MIRNA_RUN_MEMORY_GB" --submit-script "$ENTRY_DIR/run.slurm" || return 2
fi
