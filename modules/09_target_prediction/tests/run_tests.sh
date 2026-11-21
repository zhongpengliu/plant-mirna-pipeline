#!/usr/bin/env bash
# 09 输入契约测试：不启动预测软件，不扫描巨大文件。
set -euo pipefail
MODULE_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)"
ROOT="$(cd -- "$MODULE_DIR/../.." && pwd)"
PYTHON="${PYTHON3_8:-python3.8}"
command -v "$PYTHON" >/dev/null || PYTHON=python3
export PYTHONPATH="$ROOT/scripts:$MODULE_DIR/lib${PYTHONPATH:+:$PYTHONPATH}"
cd "$ROOT"
echo "测试解释器：$PYTHON"
"$PYTHON" -m unittest discover -s "$MODULE_DIR/tests" -p "test_*.py" -v
echo "09 契约测试通过。"
