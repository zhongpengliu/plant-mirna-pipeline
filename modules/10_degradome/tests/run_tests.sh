#!/usr/bin/env bash
# 独立 10 契约测试：登录节点可跑，不启动 PAREsnip2，不扫描巨大文件。
set -euo pipefail
MODULE_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)"
ROOT="$(cd -- "$MODULE_DIR/../.." && pwd)"
PYTHON="${PYTHON3_8:-python3.8}"
command -v "$PYTHON" >/dev/null || PYTHON=python3
export PYTHONPATH="$ROOT/scripts:$MODULE_DIR/lib${PYTHONPATH:+:$PYTHONPATH}"
cd "$ROOT"
echo "测试解释器：$PYTHON"
"$PYTHON" -m unittest discover -s "$MODULE_DIR/tests" -p "test_*.py" -v
echo "跨根清单与版本入口回归："
"$PYTHON" -m unittest tests.test_manifest_identity tests.test_module_identity -v
echo "全部测试通过。"
