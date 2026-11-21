#!/usr/bin/env bash
# 09 第 02 步：五款软件依次预测（可传软件名只跑一款）（代码与结果在 02_predict/）
exec bash "$(dirname -- "${BASH_SOURCE[0]}")/../02_predict/run.sh" "$@"
