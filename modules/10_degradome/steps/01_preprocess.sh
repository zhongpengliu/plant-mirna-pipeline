#!/usr/bin/env bash
# 10 第 01 步：降解组 reads 预处理（代码与结果在 01_preprocess/）
exec bash "$(dirname -- "${BASH_SOURCE[0]}")/../01_preprocess/run.sh" "$@"
