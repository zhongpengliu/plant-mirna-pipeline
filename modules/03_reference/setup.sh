#!/usr/bin/env bash
# 03 参考基因组检查与索引：环境安装（登录节点，可联网）。只装本模块用到的环境，不启动分析。
# 环境定义在工程根目录共享的 pixi.toml / pixi.lock（--frozen 按锁安装，不重新求解）。
set -euo pipefail
MIRNA_CONFIG_OPTIONAL=1 source "$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)/../../scripts/module.sh" "$(dirname -- "${BASH_SOURCE[0]}")"
install_envs mirna-core mirna-mirdp2
verify_envs mirna-core   # 03 只用 mirna-mirdp2 的 bowtie；该环境由 04 准备 Rfam 后核验
echo "03 环境就绪（mirna-core mirna-mirdp2）；未启动分析。"
