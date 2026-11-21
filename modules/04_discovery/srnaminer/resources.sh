#!/usr/bin/env bash
# Bowtie 逐库比对，后续文库任务按独立上限排队。
# DetectKnownMiR 每个 Java 任务另启动一个固定双线程 BLAST，故按两核/任务预算。
srnaminer_resources() {
    local sample_count="$1" heap="${SRNAMINER_JAVA_GB:-32}" jobs="${SRNAMINER_JOBS:-auto}"
    local threads="" settings overhead cpu_limit memory_limit limit
    settings=$("${discovery_python[@]}" "$discovery_dir/discovery.py" srnaminer-resources \
        --root "$root" --threads "$MIRNA_THREADS") || return 1
    [[ "$heap" =~ ^[1-9][0-9]*$ ]] || { echo "SRNAMINER_JAVA_GB 必须是正整数。" >&2; return 1; }
    overhead=$(( (heap + 3) / 4 )); (( overhead >= 8 )) || overhead=8
    cpu_limit=$(( MIRNA_THREADS / 2 )); (( cpu_limit >= 1 )) || cpu_limit=1
    memory_limit=$(( (MIRNA_MEMORY_GB - 8) / (heap + overhead) ))
    (( memory_limit >= 1 )) || { echo "sRNAminer 内存预算不足：至少需要 $((heap + overhead + 8)) GiB。" >&2; return 1; }
    limit="$cpu_limit"
    (( limit <= memory_limit )) || limit="$memory_limit"
    if [[ -n "$settings" ]]; then
        read -r threads jobs <<< "$settings"
        (( jobs <= limit )) || jobs="$limit"
    elif [[ "$jobs" == auto ]]; then
        jobs="$limit"
    elif [[ ! "$jobs" =~ ^[1-9][0-9]*$ ]]; then
        echo "SRNAMINER_JOBS 必须是 auto 或正整数。" >&2
        return 1
    fi
    if (( jobs > limit )); then
        echo "sRNAminer 需要同时处理 $jobs 库，超过 CPU 或内存允许的上限 ${limit}。" >&2
        return 1
    fi
    # 配置表示并发上限，换成更少的样本时自动缩减，不要求用户改资源配置。
    (( jobs <= sample_count )) || jobs="$sample_count"
    srnaminer_jobs="$jobs"
    srnaminer_threads="${threads:-$jobs}"
    srnaminer_java_options="-Xmx${heap}g -XX:+UseSerialGC"
    srnaminer_budget_gb=$((jobs * (heap + overhead) + 8))
    echo "sRNAminer 资源：${jobs} 个任务，单 JVM 堆 ${heap} GiB；含余量估算 ${srnaminer_budget_gb}/${MIRNA_MEMORY_GB} GiB（不是 RSS 硬限制）。"
}
