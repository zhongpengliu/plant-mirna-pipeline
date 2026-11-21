#!/usr/bin/env bash
# 调用 sRNAminer 官方 Java 靶标引擎，保留被 Python 包装器隐藏的诊断。
tool_dir="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
source "$tool_dir/../_common.sh"
# 作者会在 target FASTA 所在目录生成索引/分片；必须实际复制，不能用共享输入链接。
cp -- "$input_dir/mature.fa" "$work_dir/mature.fa"
cp -- "$input_dir/transcripts.fa" "$work_dir/transcripts.fa"
mirna_env mirna-srnaminer python3 "$tool_dir/run_java.py" \
    --work-dir "$work_dir" --log-dir "$tool_dir/logs" --threads "$threads" \
    --output "$results_dir/targets.raw.tsv.partial"
mv -- "$results_dir/targets.raw.tsv.partial" "$results_dir/targets.raw.tsv"
touch "$results_dir/complete.done"
echo "sRNAminer 正式预测完成：$results_dir/targets.raw.tsv；零字节可表示零命中。"
