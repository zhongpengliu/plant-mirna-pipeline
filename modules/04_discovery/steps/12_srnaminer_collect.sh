#!/usr/bin/env bash
# 04 第 12 步：整理 sRNAminer 候选（代码与结果在 srnaminer/）
set -euo pipefail
here="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)"
source "$here/../../scripts/project.sh"
mirna_env mirna-core python3 "$here/srnaminer/03_collect.py"
