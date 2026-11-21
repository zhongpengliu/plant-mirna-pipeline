#!/usr/bin/env bash
# 正常安装四个独立靶标环境；已有 sRNAminer 可作第五路预测。
# 可选 psrobot、tapir 或 mirnatarget：仅安装对应工具。
# 09 的 setup.sh 用 --sources-only：环境已由 setup.sh 创建，版本由核验统一保存。
# 这里只安装并检查入口，不运行示例、数据预测或模块 09。
set -euo pipefail

script_dir="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
project_dir="$(cd -- "$script_dir/../../../.." && pwd)"
MIRNA_CONFIG_OPTIONAL=1 source "$project_dir/scripts/project.sh"
[[ "$(uname -s)" == Linux && "$(uname -m)" == x86_64 ]] || { echo "仅供 Linux x86_64 服务器使用。" >&2; exit 1; }
[[ $# -le 1 ]] || { echo "用法：bash install_target_tools.sh [psrobot|tapir|mirnatarget|--sources-only]" >&2; exit 1; }
mode="${1:-all}"
case "$mode" in
  all|--sources-only) env_names=(mirna-targetfinder mirna-psrobot mirna-tapir mirna-mirnatarget) ;;
  psrobot|tapir|mirnatarget) env_names=("mirna-$mode") ;;
  *) echo "未知安装选项：${mode}；可选 psrobot、tapir、mirnatarget 或 --sources-only。" >&2; exit 1 ;;
esac
mkdir -p "$project_dir/logs/setup"
exec > >(tee "$project_dir/logs/setup/09_install_target_tools.log") 2>&1

if [[ "$mode" != --sources-only ]]; then
  source "$project_dir/scripts/env.sh"
  env_create "${env_names[@]}"
fi
# TargetFinder 随 Bioconda 安装；其余入口使用固定作者源码。
if [[ "$mode" == all || "$mode" == --sources-only || "$mode" == psrobot ]]; then
  mirna_env mirna-psrobot bash "$script_dir/install_psrobot.sh"
fi
if [[ "$mode" == all || "$mode" == --sources-only || "$mode" == tapir ]]; then
  mirna_env mirna-tapir bash "$script_dir/install_tapir.sh"
fi
if [[ "$mode" == all || "$mode" == --sources-only || "$mode" == mirnatarget ]]; then
  mirna_env mirna-mirnatarget bash "$script_dir/install_mirnatarget.sh"
fi

if [[ "$mode" != --sources-only ]]; then
  for env_name in "${env_names[@]}"; do
    bash "$project_dir/scripts/verify_envs.sh" "$env_name"
  done
fi
echo "靶标工具正常安装完成：${env_names[*]}；源码补丁已自动处理，尚未运行预测。"
