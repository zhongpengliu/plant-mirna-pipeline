#!/usr/bin/env bash
# 手工使用工作流内 pixi（带目录内 PIXI_HOME、缓存与配置；不需要改 PATH），例如在登录节点：
#   bash scripts/pixi.sh install --frozen -e mirna-qc
#   bash scripts/pixi.sh list -e mirna-qc
set -euo pipefail
source "$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)/mirna_env.sh"
mirna_pixi "$@"
