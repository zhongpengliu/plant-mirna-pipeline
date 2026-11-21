#!/usr/bin/env bash
# 09 第 01 步：准备成熟序列与剪接转录本（代码与结果在 01_prepare_inputs/）
exec bash "$(dirname -- "${BASH_SOURCE[0]}")/../01_prepare_inputs/run.sh" "$@"
