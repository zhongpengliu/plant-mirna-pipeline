#!/usr/bin/env bash
# 软件安装总入口：只在可联网的登录节点运行；计算节点上的分析从不安装。
# 先装工作流内固定版本的 pixi（tools/pixi）和公共 mirna-core，再依次运行各模块的 setup.sh
# （每个模块只从共享 pixi.toml / pixi.lock 装自己的环境和非 conda 软件），最后统一核验并冻结版本。
#   bash setup.sh                       全部模块
#   bash setup.sh 04 09                 只装指定模块（pixi 与 mirna-core 总是先装；01 表示阶段 01 的全部子模块）
#   bash setup.sh --existing            不创建环境，使用已有 mirna-* 环境（如 MIRNA_ENV_BACKEND=micromamba）
#   bash setup.sh --rebuild [--online]  目录搬动 / 复制后：从目录内缓存离线重建全部 pixi 环境，再重放各模块的软件安装
#   bash setup.sh --check               安装前预检（配置、样本、磁盘），写 state/preflight.tsv；不安装
# 离线拿 pixi：MIRNA_PIXI_ARCHIVE=<pixi-x86_64-unknown-linux-musl.tar.gz> bash setup.sh
# 只核验（计算节点也可）：bash scripts/verify_envs.sh [环境名]。新分析工程填写 config/ 后从模块 01a 开始，不需再次安装。
set -euo pipefail
root="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
selected=(); mode=install; online=false
for arg in "$@"; do
    case "$arg" in
        --existing) export MIRNA_SETUP_EXISTING=1 ;;
        --rebuild) mode=rebuild ;;
        --online) online=true ;;
        --check) mode=check ;;
        -h|--help) sed -n '2,11p' "$0"; exit 0 ;;
        -*) echo "未知选项：$arg（见 bash setup.sh --help）" >&2; exit 2 ;;
        *) selected+=("$arg") ;;
    esac
done
[[ "$mode" == install || ${#selected[@]} -eq 0 ]] || { echo "--rebuild / --check 不接受模块参数。" >&2; exit 2; }

if [[ "$mode" == check ]]; then
    if [[ ! -f "$root/config/project.env" ]]; then
        cp "$root/config/project.env.template" "$root/config/project.env"
        echo "已从模板创建 config/project.env；填写后重跑 bash setup.sh --check。"; exit 2
    fi
    exec bash "$root/scripts/preflight.sh"
fi

modules=()
for setup in "$root"/modules/[0-9]*/setup.sh; do
    m="$(basename "$(dirname "$setup")")" keep=$(( ${#selected[@]} == 0 ))
    for s in "${selected[@]}"; do [[ "$m" == "$s" || "$m" == "$s"_* || "$m" == "$s"[a-z]_* ]] && keep=1; done   # 01 = 阶段 01 的 01a/01b/01c
    (( keep )) && modules+=("$m")
done
(( ${#modules[@]} )) || { echo "未找到模块：${selected[*]}" >&2; exit 2; }

MIRNA_CONFIG_OPTIONAL=1 source "$root/scripts/project.sh"
source "$root/scripts/env.sh"
[[ "$env_backend" != pixi ]] || install_pixi
if [[ "$mode" == rebuild ]]; then
    [[ "$env_backend" == pixi ]] || { echo "--rebuild 只用于 pixi 后端。" >&2; exit 2; }
    # 只删除本工作区的环境目录（精确路径）；包缓存与锁文件保留，版本与原环境逐包相同
    rm -rf -- "$pixi_workspace/.pixi/envs"
    mirna_pixi install --frozen --all --offline="$([[ $online == true ]] && echo false || echo true)" --manifest-path "$pixi_manifest"
    for env_name in $(all_env_names); do pixi_bioc_data "$env_name"; done   # R 数据包从目录内缓存安装
    export MIRNA_SETUP_EXISTING=1   # 环境已就绪，下面只重放各模块的源码工具（用共享目录中已核验的归档）
fi
[[ "${MIRNA_SETUP_EXISTING:-0}" == 1 ]] || env_create mirna-core
# 全部安装时各模块不单独核验，最后统一核验并写全环境版本表；只装部分模块时由各模块核验自己的环境。
(( ${#selected[@]} )) || export MIRNA_SETUP_TOP=1
for m in "${modules[@]}"; do
    echo "==== setup: $m ===="
    bash "$root/modules/$m/setup.sh"
done
(( ${#selected[@]} )) || bash "$root/scripts/verify_envs.sh"
echo "软件准备完成（${modules[*]}）。以后新工程复用这些安装，填写 config/ 后从模块 01a 开始。"
