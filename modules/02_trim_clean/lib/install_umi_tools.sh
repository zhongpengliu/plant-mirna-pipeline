#!/usr/bin/env bash
# v2.2.0：确认 mirna-qc 有 UMI-tools 1.1.6（02 的 qiaseq_umi 分支需要）。
# pixi 后端：umi_tools=1.1.6 已在 envs/01_qc.yml → pixi.lock 中，只核对。
# micromamba 后端：服务器已有的旧 mirna-qc 可能没有，补装时 --freeze-installed 防止改动已钉死的 QC 软件版本。
set -euo pipefail
project_dir="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/../../.." && pwd)"
MIRNA_CONFIG_OPTIONAL=1 source "$project_dir/scripts/project.sh"
version=1.1.6
if mirna_env mirna-qc umi_tools --version 2>/dev/null | grep -q "version: ${version}\$"; then
    echo "mirna-qc 已有 UMI-tools ${version}。"
    exit 0
fi
[[ "${MIRNA_ENV_BACKEND:-pixi}" == micromamba ]] || {
    echo "ERROR: mirna-qc 缺少 UMI-tools ${version}；pixi 环境应与 pixi.lock 一致，请在登录节点运行 bash setup.sh 02。" >&2; exit 1; }
micromamba install -y -n mirna-qc --freeze-installed -c conda-forge -c bioconda "umi_tools=${version}"
mirna_env mirna-qc umi_tools --version
echo "UMI-tools ${version} 已装入 mirna-qc；请重跑 bash scripts/verify_envs.sh mirna-qc 更新版本锁。"
