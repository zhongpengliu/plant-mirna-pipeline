#!/usr/bin/env bash
# 01c 第 01 步：miRTrace qc（原始 FASTQ；协议与接头取自 01b 的 library_structure.json）+ 逐样本汇总表。
# 输出目录：$MIRNA_OUTDIR/01c_mirtrace（未设 MIRNA_OUTDIR 时为 modules/01c_mirtrace/results）；每次运行覆盖本模块输出。
set -euo pipefail

root="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/../../.." && pwd)"
source "$root/scripts/project.sh"
cd "$root"
lib="$root/modules/01c_mirtrace/lib/mirtrace.py"
OUT="$(mirna_env mirna-core python3 "$root/scripts/project.py" outdir 01c_mirtrace)"
mkdir -p "$OUT/logs"
exec > >(tee "$OUT/logs/run.log") 2>&1
echo "01c 输出目录：$OUT"

# The vendor mirtrace wrapper sets -Xms/-Xmx to half of the host physical RAM.
# Under a Slurm cgroup this can exceed the allocation and crash Java; a failed
# catalog query must not be reported as "species not in the built-in library".
run_mirtrace() {
    local heap_mb="$1"
    shift
    mirna_env mirna-qc bash -c 'jar="$(dirname "$(readlink -f "$(command -v mirtrace)")")/mirtrace.jar"
                                exec java -Xms"$1"m -Xmx"$1"m -jar "$jar" "${@:2}"' _ "$heap_mb" "$@"
}

params="$(mirna_env mirna-core python3 "$lib" prepare "$OUT")"
IFS=$'\t' read -r protocol species heap custom_db <<< "$params"
if [[ -z "$custom_db" ]]; then
    list_species_heap="${MIRTRACE_LIST_SPECIES_HEAP_MB:-512}"
    if ! species_list="$(run_mirtrace "$list_species_heap" --list-species)"; then
        echo "miRTrace --list-species failed with a bounded ${list_species_heap}M heap. This is a tool/resource failure, not evidence that species=${species} is absent from the built-in library." >&2
        exit 1
    fi
    awk '{print $1}' <<<"$species_list" | grep -qx -- "$species" || {
        echo "mirtrace.species=$species 不在 miRTrace 自带物种库中（mirtrace --list-species）；请改 config.yaml。" >&2; exit 1; }
fi
threads="${SLURM_CPUS_PER_TASK:-$MIRNA_THREADS}"
echo "miRTrace qc：protocol=$protocol species=$species heap=${heap}M threads=$threads${custom_db:+ custom_db=$custom_db}"

rm -rf "$OUT/mirtrace"
run_mirtrace "$heap" \
    qc --species "$species" --protocol "$protocol" --config "$OUT/mirtrace_config.csv" \
    --output-dir "$OUT/mirtrace" --num-threads "$threads" --title "miRTrace QC (${protocol}, ${species})" \
    ${custom_db:+--custom-db-folder "$custom_db"}
[[ -s "$OUT/mirtrace/mirtrace-results.json" && -s "$OUT/mirtrace/mirtrace-report.html" ]] || {
    echo "miRTrace 没有生成报告（见上方输出；内存不足时调大 config.yaml 的 mirtrace.heap_mb 与 run.slurm 的 --mem）。" >&2; exit 1; }

mirna_env mirna-core python3 "$lib" summarize "$OUT"
echo "报告：$OUT/mirtrace/mirtrace-report.html；汇总：$OUT/mirtrace_summary.tsv"
