#!/usr/bin/env bash
# TAPIR-hybrid：直接运行作者 trh 引擎，再用作者 hybrid_parser 筛选。
tool_dir="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
source "$tool_dir/../_common.sh"
marker="$MIRNA_SHARED_ROOT/metadata/tapir_canpair_bounds_v1.sha256"
[[ -f "$marker" ]] || { echo "TAPIR 正常安装记录缺失，请运行：bash $project_dir/modules/09_target_prediction/lib/install/install_target_tools.sh tapir" >&2; exit 1; }
max_target="$(awk -F '\t' '$1=="transcripts_max_nt" {print $2}' "$step_dir/inputs/SUMMARY.tsv")"
max_query="$(awk -F '\t' '$1=="mature_max_nt" {print $2}' "$step_dir/inputs/SUMMARY.tsv")"

# 这些引擎参数与官方 tapir_hybrid 包装器一致；-m/-n 只分配足够的序列缓存。
# 直接调用可捕获引擎非零退出，避免包装器把引擎失败隐藏为成功。
mirna_env mirna-tapir bash -c '
    set -euo pipefail
    [[ "$(wc -l < "$1")" -eq 4 ]] || exit 1
    [[ "$(sed -n "1s/ .*//p" "$1")" == "$(sha256sum "$2" | cut -d " " -f 1)" ]] || exit 1
    for tool in trh tapir_hybrid hybrid_parser; do
        current="$(sha256sum "$(command -v "$tool")")"
        grep -Fxq "$current" "$1" || { echo "当前 TAPIR 与共享安装哈希不符，请通过 install_target_tools.sh tapir 更新安装。" >&2; exit 1; }
    done
    shift 2
    exec bash "$@"
' bash "$marker" "$project_dir/modules/09_target_prediction/lib/install/patches/tapir_canpair_bounds.patch" \
    "$tool_dir/run_engine.sh" "$input_dir/mature.fa" "$input_dir/transcripts.fa" \
    "$max_target" "$max_query" "$threads" \
    > "$results_dir/hybrid.raw.txt.partial" 2> "$tool_dir/logs/trh.stderr.log"
mv -- "$results_dir/hybrid.raw.txt.partial" "$results_dir/hybrid.raw.txt"
# 植物常规靶标模式，不启用 mimic；两项筛选阈值均沿用作者默认。
mirna_env mirna-tapir hybrid_parser --score 4 --mfe_ratio 0.7 --mimic 0 \
    < "$results_dir/hybrid.raw.txt" > "$results_dir/targets.raw.txt.partial" \
    2> "$tool_dir/logs/parser.stderr.log"
mv -- "$results_dir/targets.raw.txt.partial" "$results_dir/targets.raw.txt"
touch "$results_dir/complete.done"
echo "TAPIR-hybrid 正式预测完成：$results_dir/targets.raw.txt；仅有参数注释可表示零命中。"
