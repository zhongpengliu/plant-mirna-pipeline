#!/usr/bin/env bash
# 04 第 05 步：核对 miRador 结果（代码与结果在 mirador/）
exec bash "$(dirname -- "${BASH_SOURCE[0]}")/../mirador/03_check.sh" "$@"
