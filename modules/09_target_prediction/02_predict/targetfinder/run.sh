#!/usr/bin/env bash
# 输入：全部成熟序列、全部剪接转录本；输出：作者原始 table 格式。
tool_dir="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
source "$tool_dir/../_common.sh"

# 已进入独立 work：对外保留绝对路径，对旧 FASTA 只传短文件名。
# 链接不复制或改写序列；TMPDIR=. 让作者生成的临时查询文件也使用短路径。
ln -s -- "$input_dir/mature.fa" mature.fa
ln -s -- "$input_dir/transcripts.fa" transcripts.fa
export TMPDIR=.
rm -f -- "$work_dir/aligner.failed"
rm -f -- "$results_dir/targets.raw.tsv.partial"
: > "$tool_dir/logs/aligner.stderr.log"
# -c 4 沿用作者默认上限；转录本已按转录方向书写，所以不加 -r。
mirna_env mirna-targetfinder bash -c '
    set -eu
    TARGETFINDER_ALIGNER="$(command -v ssearch36)"
    export TARGETFINDER_ALIGNER
    export TARGETFINDER_LOG_DIR="$2"
    export TARGETFINDER_FAILURE="$3"
    export PATH="$1/shims:$PATH"
    shift 3
    exec targetfinder_threads.pl "$@"
' bash "$tool_dir" "$tool_dir/logs" "$work_dir/aligner.failed" \
    -f mature.fa -d transcripts.fa \
    -c 4 -t "$threads" -p table -o "$results_dir/targets.raw.tsv.partial" \
    2> "$tool_dir/logs/tool.stderr.log"
# 作者批量入口可能未传播子任务错误；不要把明确错误当成零命中。
if [[ -f "$work_dir/aligner.failed" ]] || grep -Eqi 'not found|cannot|error|died|aborted|segmentation|thread .*terminated' "$tool_dir/logs/tool.stderr.log"; then
    echo "TargetFinder 报告错误，请看 logs/aligner.stderr.log 和 logs/tool.stderr.log。" >&2; exit 1
fi
mv -- "$results_dir/targets.raw.tsv.partial" "$results_dir/targets.raw.tsv"
touch "$results_dir/complete.done"
echo "TargetFinder 正式预测完成：$results_dir/targets.raw.tsv"
