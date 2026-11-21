#!/usr/bin/env bash
# 统一的软件环境调用（被 project.sh 引入；不需要工程配置的脚本也可单独 source 本文件）。
#   mirna_env <环境名> <命令…>       在环境中运行命令（只运行，从不安装）
#   mirna_env_list <环境名> [--json]  输出环境的包清单（写入结果 logs，记录实际软件版本）
#   mirna_pixi <pixi 参数…>           使用工作流内 pixi 及其状态（安装脚本与 scripts/pixi.sh 使用）
# 后端 MIRNA_ENV_BACKEND（环境名两种后端相同，均来自 envs/*.yml 的 name）：
#   pixi（默认）  pixi run --frozen --no-install -m <清单> -e <环境名> -x <命令…>
#                 版本严格取自 pixi.lock；环境缺失时立即失败（计算节点不联网，绝不在分析中安装）
#   micromamba    micromamba run -n <环境名> <命令…>（服务器已有 mirna-* 环境的回退方式）
#   direct        只用于测试/开发：忽略环境名，直接用 PATH 中的命令
# pixi 的一切都在工作流目录内（不读写 ~/.pixi、不用全局配置、不改 PATH）：
#   <工作区>/pixi.toml、pixi.lock               工作区 = 清单所在目录，默认本代码根；
#                                               MIRNA_PIXI_MANIFEST 可指向另一份已安装的工作流（多工程共用环境）
#   <工作区>/.pixi/envs/<环境名>                环境
#   <工作区>/tools/pixi/config.toml             配置（PIXI_CONFIG_FILE，随代码分发）
#   $MIRNA_PIXI_ROOT/{bin/pixi,home,cache}     pixi 程序、PIXI_HOME、包缓存；默认 <工作区>/tools/pixi
# MIRNA_PIXI 可指定 pixi 程序。Python 侧对应 scripts/project.py 的 tool_cmd()（生成同样的命令）。
export PYTHONDONTWRITEBYTECODE=1   # 不在代码树内生成 __pycache__
_mirna_code_root="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)"

# 输出：工作区 清单 pixi程序 状态根（空格分隔，路径含空格时 project.sh 已拒绝）
_mirna_pixi_paths() {
    local manifest="${MIRNA_PIXI_MANIFEST:-$_mirna_code_root/pixi.toml}" ws root
    ws="$(dirname -- "$manifest")"
    root="${MIRNA_PIXI_ROOT:-$ws/tools/pixi}"
    echo "$ws" "$manifest" "${MIRNA_PIXI:-$root/bin/pixi}" "$root"
}
mirna_pixi() {
    local ws manifest bin root
    read -r ws manifest bin root < <(_mirna_pixi_paths)
    [[ -x "$bin" ]] || { echo "ERROR: 未找到工作流内的 pixi：$bin。请在登录节点运行 bash $ws/setup.sh。" >&2; return 127; }
    env PIXI_HOME="$root/home" PIXI_CACHE_DIR="$root/cache" \
        PIXI_CONFIG_FILE="$ws/tools/pixi/config.toml" "$bin" "$@"
}
_mirna_pixi_env_ready() {
    local ws manifest bin root
    read -r ws manifest bin root < <(_mirna_pixi_paths)
    local meta="$ws/.pixi/envs/$1/conda-meta" recorded
    if [[ ! -d "$meta" ]]; then
        echo "ERROR: pixi 环境 $1 未安装（$ws/.pixi/envs/$1）。分析步骤不会自动安装；" \
             "请在可联网的登录节点运行 bash $ws/setup.sh（只装某模块：bash $ws/setup.sh <模块编号>）。" >&2
        return 3
    fi
    # conda 环境内含绝对路径，不可搬动；pixi 在 conda-meta/pixi_env_prefix 记录安装位置
    recorded="$(cat "$meta/pixi_env_prefix" 2>/dev/null || true)"
    if [[ -n "$recorded" && "$recorded" != "$ws/.pixi/envs/$1"* ]]; then
        echo "ERROR: 工作流目录已移动（环境装于 ${recorded%/conda-meta}）。请在登录节点运行" \
             "bash $ws/setup.sh --rebuild，从目录内缓存离线重建环境。" >&2
        return 3
    fi
}
mirna_env() {
    local env_name="$1"; shift
    case "${MIRNA_ENV_BACKEND:-pixi}" in
        pixi) _mirna_pixi_env_ready "$env_name" || return
              mirna_pixi run --frozen --no-install --manifest-path "$(_mirna_pixi_paths | cut -d ' ' -f 2)" -e "$env_name" -x "$@" ;;
        micromamba) micromamba run -n "$env_name" "$@" ;;
        direct) "$@" ;;
        *) echo "未知 MIRNA_ENV_BACKEND=${MIRNA_ENV_BACKEND}（可选 pixi|micromamba|direct）" >&2; return 2 ;;
    esac
}
mirna_env_list() {
    local env_name="$1"; shift
    case "${MIRNA_ENV_BACKEND:-pixi}" in
        pixi) _mirna_pixi_env_ready "$env_name" || return
              mirna_pixi list --frozen --no-install --manifest-path "$(_mirna_pixi_paths | cut -d ' ' -f 2)" \
                  -e "$env_name" "$@" | sed 's/\x1b\[[0-9;]*m//g' ;;   # pixi list 总带颜色码
        micromamba) micromamba list -n "$env_name" "$@" ;;
        direct) echo "MIRNA_ENV_BACKEND=direct：未记录 $env_name 的包清单" ;;
        *) mirna_env "$env_name" true ;;
    esac
}
