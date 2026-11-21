#!/usr/bin/env bash
# 所有模块共用：工程位置由本文件决定，数据与参数由当前工程配置决定。
# 安装工具可先设置 MIRNA_CONFIG_OPTIONAL=1；分析必须有 project.env。
_mirna_project_dir="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)"
MIRNA_RUN_ROOT="$_mirna_project_dir"
# 清除调用 shell 中可能残留的上一工程输入；共享根目录可由调用者显式指定。
unset MIRNA_SOURCE_ROOT MIRNA_REF_DIR MIRNA_RAW_DIR MIRNA_GENOME_FASTA MIRNA_GENE_GFF3 MIRNA_TE_GFF MIRNA_MD5_FILE
unset MIRNA_RFAM_FASTA MIRNA_MIRBASE_MATURE MIRNA_MIRBASE_VERSION MIRNA_MIRBASE_ORGANISMS MIRNA_MIRBASE_TAXON MIRNA_MAX_ADAPTER_RESIDUAL_PCT
unset MIRNA_ORGANISM MIRNA_TRIM_MODE MIRNA_UMI_MODE MIRNA_MIN_LENGTH MIRNA_MAX_LENGTH MIRNA_TRIM_CORES
unset MIRADOR_EINVERTED_JOBS MIRADOR_ANNOTATION_JOBS MIRNA_OUTDIR
# 模块参数：调用者所在模块的 config.sh（先读，project.env 中同名项优先，兼容旧工程配置）。
_mirna_caller="$(readlink -f -- "${BASH_SOURCE[1]:-/}" 2>/dev/null || true)"
_mirna_physical="$(cd -- "$_mirna_project_dir" && pwd -P)"
if [[ "$_mirna_caller" == "$_mirna_physical"/modules/*/* ]]; then
    _mirna_caller="${_mirna_caller#"$_mirna_physical"/modules/}"
    MIRNA_MODULE_DIR="$_mirna_project_dir/modules/${_mirna_caller%%/*}"
fi
if [[ -n "${MIRNA_MODULE_DIR:-}" && -f "$MIRNA_MODULE_DIR/config.sh" ]]; then
    set -a
    source "$MIRNA_MODULE_DIR/config.sh" || { set +a; return 1; }
    set +a
fi
if [[ -f "$_mirna_project_dir/config/project.env" ]]; then
    set -a
    source "$_mirna_project_dir/config/project.env" || { set +a; return 1; }
    set +a
elif [[ "${MIRNA_CONFIG_OPTIONAL:-0}" != 1 ]]; then
    echo "缺少当前工程配置：$_mirna_project_dir/config/project.env；请从 project.env.template 填写。" >&2
    return 1
fi
# 旧配置中的 RUN_ROOT 也不能把本工程输出引向另一个工程。
export MIRNA_RUN_ROOT="$_mirna_project_dir"
export MIRNA_SHARED_ROOT="${MIRNA_SHARED_ROOT:-${HOME}/.local/share/plant-mirna}"
export MIRNA_THREADS="${MIRNA_THREADS:-12}" MIRNA_MEMORY_GB="${MIRNA_MEMORY_GB:-96}"
[[ "$MIRNA_SHARED_ROOT" = /* ]] || { echo "MIRNA_SHARED_ROOT 必须是绝对路径。" >&2; return 1; }
# 上游 Perl/Python 工具会拼接 shell 命令；提前限制工程/软件路径，而非静默转义失败。
for _mirna_path in "$MIRNA_RUN_ROOT" "$MIRNA_SHARED_ROOT"; do
    [[ "$_mirna_path" =~ ^[a-zA-Z0-9_./-]+$ ]] || {
        echo "上游软件不支持此工程/公共软件路径：${_mirna_path}；请仅用英文、数字、下划线、点和短横线，勿含空格或中文。" >&2; return 1;
    }
done
[[ "$MIRNA_THREADS" =~ ^[1-9][0-9]*$ && "$MIRNA_MEMORY_GB" =~ ^[1-9][0-9]*$ ]] || {
    echo "线程数和内存 GB 必须是正整数。" >&2; return 1;
}
# 显式运行覆盖优先于 project.env，与 scripts/run_config.py 契约一致。
if [[ -f "$_mirna_project_dir/scripts/run_config.sh" ]]; then
    # shellcheck source=run_config.sh
    source "$_mirna_project_dir/scripts/run_config.sh" || return 1
    mirna_apply_run_overlay || return 1
fi
# v2.2.0：可选的运行结果根目录（推荐 workflow_mirna/runs/<日期>_v2.2.0）。
# 模块输出目录统一由 scripts/project.py module_outdir() 解析；本版 01b、01c 已迁移，其余见 MODULE_INTERFACE.md。
if [[ -n "${MIRNA_OUTDIR:-}" ]]; then
    [[ "$MIRNA_OUTDIR" = /* && "$MIRNA_OUTDIR" =~ ^[a-zA-Z0-9_./-]+$ ]] || {
        echo "MIRNA_OUTDIR 必须是只含英文、数字、下划线、点、短横线的绝对路径：$MIRNA_OUTDIR" >&2; return 1;
    }
    case "$MIRNA_OUTDIR/" in
        */relase/*) echo "MIRNA_OUTDIR 不能放在 relase/ 版本代码树内：$MIRNA_OUTDIR" >&2; return 1 ;;
    esac
    export MIRNA_OUTDIR
fi
source "$_mirna_project_dir/scripts/mirna_env.sh"
unset _mirna_project_dir _mirna_path _mirna_caller _mirna_physical
