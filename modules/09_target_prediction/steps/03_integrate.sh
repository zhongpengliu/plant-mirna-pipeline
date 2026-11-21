#!/usr/bin/env bash
# 09 第 03 步：整合各软件结果（代码与结果在 03_integrate/）
exec bash "$(dirname -- "${BASH_SOURCE[0]}")/../03_integrate/run.sh" "$@"
