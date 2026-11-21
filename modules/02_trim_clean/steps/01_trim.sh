#!/usr/bin/env bash
# 02 第 01 步：按 01b 结论逐样本去接头（UMI/随机碱基/polyA 分支），得到 clean reads
set -euo pipefail

root="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/../../.." && pwd)"
source "$root/scripts/project.sh"
cd "$root"
mkdir -p modules/02_trim_clean/{results,inputs,logs}
exec > >(tee modules/02_trim_clean/logs/01_run.log) 2>&1
# v2.2.0：建库结构（是否有 UMI、随机碱基、polyA）由 01b 的 library_structure.json 决定，
# 不再要求 MIRNA_UMI_MODE=none；缺少 json 时 check_library_config.py 会停止并提示先跑 01b。
for value in "${MIRNA_MIN_LENGTH:-}" "${MIRNA_MAX_LENGTH:-}" "${MIRNA_TRIM_CORES:-}"; do
    [[ "$value" =~ ^[1-9][0-9]*$ ]] || { echo "需填写正整数长度阈值和 trim 核数。" >&2; exit 1; }
done
[[ "$MIRNA_MIN_LENGTH" -le "$MIRNA_MAX_LENGTH" ]] || { echo "最短长度不能超过最长长度。" >&2; exit 1; }
# 先检查 config.yaml、MIRNA_TRIM_MODE、全部样本的建库信息与 01b 结论，避免运行一半才发现冲突。
mirna_env mirna-core python3 "$root/scripts/check_library_config.py"
mirna_env mirna-core python3 "$root/modules/02_trim_clean/lib/run_samples.py"
