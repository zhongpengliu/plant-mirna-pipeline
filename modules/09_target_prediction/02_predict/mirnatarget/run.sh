#!/usr/bin/env bash
# 全部成熟序列反向互补后，与转录方向的全部转录本进行 RNA 配对搜索。
tool_dir="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
source "$tool_dir/../_common.sh"
if ! mirna_env mirna-mirnatarget python3 "$tool_dir/run_prediction.py" \
    --input-dir "$input_dir" --id-map "$step_dir/inputs/id_map.tsv" \
    --work-dir "$work_dir" --results-dir "$results_dir" \
    --log-dir "$tool_dir/logs" --threads "$threads"; then
    echo "MiRNATarget 运行失败；缺少环境或命令时，请先在登录节点安装：bash modules/09_target_prediction/lib/install/install_target_tools.sh mirnatarget" >&2
    exit 1
fi
touch "$results_dir/complete.done"
echo "MiRNATarget 正式预测完成：$results_dir/targets.tsv"
