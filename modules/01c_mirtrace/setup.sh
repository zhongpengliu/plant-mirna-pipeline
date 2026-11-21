#!/usr/bin/env bash
# 01c 原始数据（阶段 01）miRTrace 专项质控：环境安装（登录节点，可联网）。只装本模块用到的环境，不启动分析。
# 环境定义在工程根目录共享的 pixi.toml / pixi.lock（--frozen 按锁安装，不重新求解）；miRTrace 在 mirna-qc 中。
set -euo pipefail
MIRNA_CONFIG_OPTIONAL=1 source "$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)/../../scripts/module.sh" "$(dirname -- "${BASH_SOURCE[0]}")"
install_envs mirna-core mirna-qc
verify_envs mirna-qc
echo "01c 环境就绪（mirna-core mirna-qc）；未启动分析。"
