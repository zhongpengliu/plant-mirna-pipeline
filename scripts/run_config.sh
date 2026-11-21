#!/usr/bin/env bash
# 运行资源覆盖：由 project.sh 在读完 project.env 之后 source。
# 只使用 MIRNA_RUN_CONTRACT / MIRNA_RUN_THREADS / MIRNA_RUN_MEMORY_GB，不读取散落的 MIRNA_THREADS 残留值。
mirna_apply_run_overlay() {
    local key value
    if [[ -n "${MIRNA_RUN_CONTRACT:-}" ]]; then
        [[ -f "$MIRNA_RUN_CONTRACT" ]] || { echo "找不到运行覆盖文件：${MIRNA_RUN_CONTRACT}" >&2; return 1; }
        while IFS= read -r line || [[ -n "$line" ]]; do
            line="${line%%#*}"
            line="${line#"${line%%[![:space:]]*}"}"
            line="${line%"${line##*[![:space:]]}"}"
            [[ -z "$line" ]] && continue
            key="${line%%=*}"
            value="${line#*=}"
            key="${key%"${key##*[![:space:]]}"}"
            value="${value#"${value%%[![:space:]]*}"}"
            value="${value%\"}" ; value="${value#\"}"
            value="${value%\'}" ; value="${value#\'}"
            case "$key" in
                MIRNA_RUN_THREADS|THREADS)
                    [[ "$value" =~ ^[1-9][0-9]*$ ]] || { echo "运行覆盖线程必须是正整数：$value" >&2; return 1; }
                    MIRNA_RUN_THREADS="$value"
                    ;;
                MIRNA_RUN_MEMORY_GB|MEMORY_GB)
                    [[ "$value" =~ ^[1-9][0-9]*$ ]] || { echo "运行覆盖内存必须是正整数：$value" >&2; return 1; }
                    MIRNA_RUN_MEMORY_GB="$value"
                    ;;
                *)
                    echo "运行覆盖文件含未知键：$key（$MIRNA_RUN_CONTRACT）" >&2
                    return 1
                    ;;
            esac
        done < "$MIRNA_RUN_CONTRACT"
    fi
    if [[ -n "${MIRNA_RUN_THREADS:-}" ]]; then
        [[ "$MIRNA_RUN_THREADS" =~ ^[1-9][0-9]*$ ]] || { echo "MIRNA_RUN_THREADS 必须是正整数。" >&2; return 1; }
        export MIRNA_THREADS="$MIRNA_RUN_THREADS"
    fi
    if [[ -n "${MIRNA_RUN_MEMORY_GB:-}" ]]; then
        [[ "$MIRNA_RUN_MEMORY_GB" =~ ^[1-9][0-9]*$ ]] || { echo "MIRNA_RUN_MEMORY_GB 必须是正整数。" >&2; return 1; }
        export MIRNA_MEMORY_GB="$MIRNA_RUN_MEMORY_GB"
    fi
    if [[ -n "${MIRNA_RUN_THREADS:-}" && -n "${MIRNA_RUN_MEMORY_GB:-}" ]]; then
        export MIRNA_RUN_THREADS MIRNA_RUN_MEMORY_GB
    fi
    [[ "$MIRNA_THREADS" =~ ^[1-9][0-9]*$ && "$MIRNA_MEMORY_GB" =~ ^[1-9][0-9]*$ ]] || {
        echo "线程数和内存 GB 必须是正整数。" >&2; return 1;
    }
    return 0
}
