#!/usr/bin/env bash
# 04 miRNA 预测（ShortStack / miRador / miRDeep-P2 / sRNAminer）：环境安装（登录节点，可联网）。只装本模块用到的环境，不启动分析。
# 环境定义在工程根目录共享的 pixi.toml / pixi.lock（--frozen 按锁安装，不重新求解）。
set -euo pipefail
MIRNA_CONFIG_OPTIONAL=1 source "$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)/../../scripts/module.sh" "$(dirname -- "${BASH_SOURCE[0]}")"
install_envs mirna-core mirna-shortstack mirna-mirador mirna-mirdp2 mirna-srnaminer
setup_step install_sources.sh       # miRador、miRDeep-P2 辅助脚本（固定提交）
setup_step prepare_mirdp2.sh        # Rfam 15.1 索引与 P2 入口
verify_envs mirna-shortstack mirna-mirador mirna-mirdp2 mirna-srnaminer
echo "04 环境就绪（mirna-core mirna-shortstack mirna-mirador mirna-mirdp2 mirna-srnaminer）；未启动分析。"
