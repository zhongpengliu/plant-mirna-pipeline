#!/usr/bin/env bash
# 09 靶基因预测：环境安装（登录节点，可联网）。只装本模块用到的环境，不启动分析。
# 环境定义在工程根目录共享的 pixi.toml / pixi.lock（--frozen 按锁安装，不重新求解）。
set -euo pipefail
MIRNA_CONFIG_OPTIONAL=1 source "$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)/../../scripts/module.sh" "$(dirname -- "${BASH_SOURCE[0]}")"
install_envs mirna-core mirna-targets mirna-targetfinder mirna-psrobot mirna-srnaminer mirna-tapir mirna-mirnatarget
setup_step install/install_target_tools.sh --sources-only   # psRobot、TAPIR、MiRNATarget（固定源码 + 补丁）
verify_envs mirna-targets mirna-targetfinder mirna-psrobot mirna-srnaminer mirna-tapir mirna-mirnatarget
echo "09 环境就绪（mirna-core mirna-targets mirna-targetfinder mirna-psrobot mirna-srnaminer mirna-tapir mirna-mirnatarget）；未启动分析。"
