#!/usr/bin/env bash
# 在已验证的 mirna-tapir 环境内运行；不依赖此环境安装 Python。
set -euo pipefail
query=$1
target=$2
max_target=$3
max_query=$4
threads=$5
query_count="$(grep -c '^>' "$query")"
workers=$threads
(( workers <= query_count )) || workers=$query_count
mkdir shards
# 连续完整 query 分片：trh 本身也是 query 在外、target 在内的循环，
# -b 10 限制每个 query/target 对；按片号拼接可保留单进程的记录顺序。
awk -v workers="$workers" -v count="$query_count" '
    /^>/ {
        shard = int(records++ * workers / count) + 1
        next_file = sprintf("shards/shard.%06d.fa", shard)
        if (file != next_file && file != "") close(file)
        file = next_file
    }
    { print > file }
' "$query"
echo "TAPIR: queries=$query_count workers=$workers; 分片及逐任务 stderr：$PWD/shards" >&2
pids=()
outputs=()
stderrs=()
for (( index=1; index<=workers; index++ )); do
    printf -v shard 'shards/shard.%06d' "$index"
    outputs+=("$shard.raw.txt")
    stderrs+=("$shard.stderr.log")
    trh -u 5 -b 10 -d 2.38,0.19 -c -m "$max_target" -n "$max_query" \
        -t "$target" -q "$shard.fa" > "$shard.raw.txt" 2> "$shard.stderr.log" &
    pids+=("$!")
done
# 等待全部已启动进程；任何失败均禁止发布原始结果和调用 parser。
failed=0
for (( index=0; index<workers; index++ )); do
    if wait "${pids[$index]}"; then
        if grep -Eqi '^query too long:|^target too long:|^Error:|Option error|^Warning:' "${outputs[$index]}" ||
            ! awk -F ':' 'NF && NF!=12 {exit 1}' "${outputs[$index]}"; then
            echo "TAPIR 分片输出错误或不是 12 个冒号分隔字段：${outputs[$index]}" >&2
            failed=1
        fi
    else
        status=$?
        echo "TAPIR 分片失败：${outputs[$index]} exit=${status}；诊断：${stderrs[$index]}" >&2
        failed=1
    fi
done
(( failed == 0 )) || exit 1
cat -- "${outputs[@]}"
