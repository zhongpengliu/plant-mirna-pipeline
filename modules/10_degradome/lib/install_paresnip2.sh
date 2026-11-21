#!/usr/bin/env bash
# 一次安装 PAREsnip2：独立环境 → 固定官方分发包 → 核验 → 保存共享安装记录。
# 已有其他 mirna-* 环境不会更新；分析模块只调用安装好的 paresnip2。
set -euo pipefail
project_dir="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/../../.." && pwd)"
MIRNA_CONFIG_OPTIONAL=1 source "$project_dir/scripts/project.sh"
[[ $# -le 1 && ( $# -eq 0 || "$1" == --existing ) ]] || {
    echo "用法：bash modules/_10_tier12_20261119/lib/install_paresnip2.sh [--existing]（安装实现复用官方 modules/10_degradome/lib）" >&2; exit 2;
}
if [[ $# -eq 0 ]]; then
    source "$project_dir/scripts/env.sh"
    env_create mirna-degradome
fi
mkdir -p "$project_dir/logs/setup"
exec > >(tee "$project_dir/logs/setup/10_install_paresnip2.log") 2>&1
mirna_env mirna-degradome python3 \
    "$project_dir/modules/10_degradome/lib/paresnip2_install.py" install \
    --shared "$MIRNA_SHARED_ROOT"
bash "$project_dir/scripts/verify_envs.sh" mirna-degradome
echo "PAREsnip2 一次性安装完成；新工程可直接运行10模块，不需重复安装。"
