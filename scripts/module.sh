#!/usr/bin/env bash
# 各模块 setup.sh / run.slurm 共用：source 本文件并传入模块目录。
#   setup.sh  ：install_envs 环境名...   从共享 pixi.toml/pixi.lock 只装本模块的环境（登录节点）
#   run.slurm ：run_module [步骤]        依次运行 steps/[0-9]*.sh，状态写 state/<模块>/status.txt
MIRNA_MODULE_DIR="$(cd -- "${1:?用法：source scripts/module.sh 模块目录}" && pwd)" || return
MIRNA_MODULE="${MIRNA_MODULE_DIR##*/}"
export MIRNA_MODULE_DIR MIRNA_MODULE
source "$MIRNA_MODULE_DIR/../../scripts/project.sh" || return
mkdir -p "$MIRNA_MODULE_DIR/logs"   # run.slurm 的 #SBATCH --output=logs/...（相对模块目录）

# ---------- 安装（只在可联网的登录节点） ----------
# 环境名 → envs/ 下的 YAML；后端与已有环境的处理见 scripts/env.sh 的 env_create
install_envs() {
    if [[ "${MIRNA_SETUP_EXISTING:-0}" == 1 ]]; then
        echo "使用已有环境（--existing）：$*"
    else
        (source "$MIRNA_RUN_ROOT/scripts/env.sh" && env_create "$@")
    fi
}
# 单独运行某模块 setup.sh 时核验本模块环境；顶层 setup.sh 最后统一核验全部环境。
verify_envs() {
    [[ "${MIRNA_SETUP_TOP:-0}" == 1 ]] && return 0
    local env
    for env; do bash "$MIRNA_RUN_ROOT/scripts/verify_envs.sh" "$env"; done
}
setup_step() { bash "$MIRNA_MODULE_DIR/lib/$1" "${@:2}"; }   # 本模块 lib/ 下的非 conda 软件安装脚本

# ---------- 运行 ----------
_mirna_status() { echo "$MIRNA_RUN_ROOT/state/$MIRNA_MODULE/status.txt"; }
module_steps() { local f; for f in "$MIRNA_MODULE_DIR"/steps/[0-9]*.sh; do f="${f##*/}"; echo "${f%.sh}"; done; }
step_ok() { grep -q "^$1=ok" "$(_mirna_status)" 2>/dev/null; }
_mirna_set_status() {   # 步骤名 [ok]：去掉旧记录；给出 ok 时写入完成时间
    local status; status="$(_mirna_status)"
    mkdir -p "${status%/*}"
    { grep -v "^$1=" "$status" 2>/dev/null || true; [[ -z "${2:-}" ]] || echo "$1=ok  $(date '+%F %T %z')"; } > "$status.tmp"
    mv "$status.tmp" "$status"
}
mark_step_ok() { _mirna_set_status "$1" ok; }

# run_module          从第一个未完成的步骤接着跑（已完成的跳过）
# run_module 03       从第 3 步重做（也可写 3 或 03_name），之后各步一并重做；之前的步骤须已完成
# run_module --list   列出步骤与状态
# 只重置状态，不删除结果：各步骤自己拒绝覆盖已有输出，需要时先按提示移走旧结果。
run_module() {
    local steps s i start="" id pipe="$MIRNA_RUN_ROOT/state/pipeline/$MIRNA_MODULE.complete.done"
    mapfile -t steps < <(module_steps)
    [[ -f "$MIRNA_MODULE_DIR/steps/${steps[0]}.sh" ]] || { echo "$MIRNA_MODULE 没有 steps/[0-9]*.sh" >&2; return 2; }
    if [[ "${1:-}" == --list ]]; then
        for s in "${steps[@]}"; do if step_ok "$s"; then echo "$s  ok"; else echo "$s  -"; fi; done
        return 0
    fi
    (( $# <= 1 )) || { echo "用法：run.slurm [步骤编号|--list]" >&2; return 2; }
    if [[ -n "${1:-}" ]]; then
        id="${1%%_*}"; [[ ${#id} == 1 ]] && id="0$id"
        for i in "${!steps[@]}"; do [[ "${steps[$i]}" == "$id"_* ]] && start=$i; done
        [[ -n "$start" ]] || { echo "无法识别的步骤：$1（可用：${steps[*]}）" >&2; return 2; }
        for s in "${steps[@]:0:$start}"; do
            step_ok "$s" || { echo "$s 还没完成，不能从 ${steps[$start]} 开始；先不带参数运行。" >&2; return 3; }
        done
    else
        for i in "${!steps[@]}"; do step_ok "${steps[$i]}" || { start=$i; break; }; done
        [[ -n "$start" ]] || { echo "$MIRNA_MODULE 的 ${#steps[@]} 步都已完成（$(_mirna_status)）；要重做请指定步骤，如 run.slurm 01。"; return 0; }
    fi
    mirna_env mirna-core python3 "$MIRNA_RUN_ROOT/scripts/pipeline_config.py" check || return
    rm -f "$pipe"
    for s in "${steps[@]:$start}"; do _mirna_set_status "$s"; done
    for i in "${!steps[@]}"; do
        s="${steps[$i]}"
        (( i < start )) && { echo "跳过 $s（已完成）"; continue; }
        echo "==== [$(date '+%F %T')] $MIRNA_MODULE / $s ===="
        bash "$MIRNA_MODULE_DIR/steps/$s.sh" || {
            echo "$MIRNA_MODULE / $s 失败；修好后再运行 run.slurm 即从这步接着跑。" >&2; return 1; }
        mark_step_ok "$s"
    done
    mkdir -p "${pipe%/*}" && date '+%F %T' > "$pipe"
    echo "$MIRNA_MODULE 全部完成；状态：$(_mirna_status)"
}
