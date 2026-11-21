#!/usr/bin/env bash
# 06b 同源分级：环境与参考库安装（登录节点，可联网）。只装本模块用到的环境与参考库，不启动分析。
# 环境定义在工程根目录共享的 pixi.toml / pixi.lock（--frozen 按锁安装，不重新求解）。
set -euo pipefail
MIRNA_CONFIG_OPTIONAL=1 source "$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)/../../scripts/module.sh" "$(dirname -- "${BASH_SOURCE[0]}")"
install_envs mirna-core
verify_envs mirna-core
setup_step install_references.sh    # miRBase / PmiREN → $MIRNA_SHARED_ROOT/references（按 config.yaml homology.databases）
echo "06b 环境与参考库就绪；未启动分析。"
