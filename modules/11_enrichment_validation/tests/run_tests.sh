#!/usr/bin/env bash
# 11 契约与最小富集测试。在登录节点用 python3.8 跑夹具，不启动分析作业。
set -euo pipefail
here="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
PY="${PYTHON3_8:-python3.8}"
command -v "$PY" >/dev/null || PY=python3
"$PY" -m unittest discover -s "$here" -p 'test_*.py' -v
