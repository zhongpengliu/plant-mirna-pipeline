#!/usr/bin/env bash
# 第 02 步：五款正式预测依次运行，不同时争用整台服务器的 CPU/内存。
# 不重复运行 01，不取交集、不关联差异结果；可指定一款软件单独重跑。
set -euo pipefail
step_dir="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
project_dir="$(cd -- "$step_dir/../../.." && pwd)"
source "$project_dir/scripts/project.sh"
export MIRNA_THREADS="${MIRNA_JOB_THREADS:-16}"
tools=(targetfinder psrobot srnaminer tapir mirnatarget)
if [[ $# -gt 1 ]]; then echo "用法：bash run.sh [targetfinder|psrobot|srnaminer|tapir|mirnatarget]" >&2; exit 1; fi
if [[ $# -eq 1 ]]; then
    case "$1" in targetfinder|psrobot|srnaminer|tapir|mirnatarget) tools=("$1");;
        *) echo "未知软件：$1" >&2; exit 1;; esac
fi

prepared="$step_dir/../01_prepare_inputs/results"
[[ -s "$prepared/SUMMARY.txt" ]] || { echo "请先完成 09/01：$prepared" >&2; exit 1; }
# 旧工具需要短编号和短行；已准备的输入经核对后原样复用。
mirna_env mirna-core python3 "$step_dir/prepare_tool_inputs.py" \
    --source-dir "$prepared/sequences" --outdir "$step_dir/inputs"
for tool in "${tools[@]}"; do
    echo "开始正式预测：$tool"
    bash "$step_dir/$tool/run.sh"
done
echo "09/02 完成：${tools[*]}。原始结果分目录保留，尚未跨软件整合。"
