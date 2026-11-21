#!/usr/bin/env bash
# 输入：同一版全部成熟序列与转录本；输出：作者原始 .gTP 格式。
tool_dir="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
source "$tool_dir/../_common.sh"
ln -sfn -- "$input_dir/mature.fa" mature.fa
ln -sfn -- "$input_dir/transcripts.fa" transcripts.fa

# 旧 C 程序的路径缓冲区仅 100 字符：只在本路 work 内使用短文件名。
# -ts 2.5 是作者默认罚分上限，-p 是线程数；其余配对规则沿用作者默认。
if ! mirna_env mirna-psrobot psRobot_tar_bounds_v1 \
    -s mature.fa -t transcripts.fa -ts 2.5 -p "$threads" -o targets.gTP.partial \
    > "$tool_dir/logs/tool.log" 2>&1; then
    echo "psRobot 修复版运行失败，请看 logs/tool.log。若缺少入口，先运行 install_target_tools.sh psrobot。" >&2
    exit 1
fi
# 作者某些输入/内存错误仍 return 0，所以同时识别日志，不将错误当作无命中。
if grep -Eqi 'cannot|error|failed|aborted|segmentation|not found' "$tool_dir/logs/tool.log"; then
    echo "psRobot 报告错误，请看 logs/tool.log。" >&2; exit 1
fi
[[ -f targets.gTP.partial ]] || { echo "psRobot 没有生成输出文件。" >&2; exit 1; }
mv -- targets.gTP.partial "$results_dir/targets.raw.gTP"
printf '%s\n' 'psRobot_tar_bounds_v1' > "$results_dir/complete.done"
echo "psRobot 正式预测完成：$results_dir/targets.raw.gTP；零字节可表示零命中。"
