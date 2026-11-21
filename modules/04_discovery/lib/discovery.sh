#!/usr/bin/env bash
# Shared discovery inputs; all sample identities come from config/samples.tsv.
discovery_dir="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
root="$(cd -- "$discovery_dir/../../.." && pwd)"
source "$root/scripts/project.sh"
root="$MIRNA_RUN_ROOT"
# Use the explicit project budget, but stop if Slurm reports a smaller allocation.
if [[ "${SLURM_CPUS_PER_TASK:-}" =~ ^[1-9][0-9]*$ ]] && (( MIRNA_THREADS > SLURM_CPUS_PER_TASK )); then
    echo "模块 04 配置需要 $MIRNA_THREADS 个 CPU，Slurm 每任务只分配 $SLURM_CPUS_PER_TASK 个。" >&2
    return 1
fi
slurm_memory_mib="${SLURM_MEM_PER_NODE:-}"
if [[ -z "$slurm_memory_mib" && "${SLURM_MEM_PER_CPU:-}" =~ ^[1-9][0-9]*$ &&
      "${SLURM_CPUS_PER_TASK:-}" =~ ^[1-9][0-9]*$ ]]; then
    slurm_memory_mib=$((SLURM_MEM_PER_CPU * SLURM_CPUS_PER_TASK))
fi
if [[ "$slurm_memory_mib" =~ ^[1-9][0-9]*$ ]] && (( 1024 * MIRNA_MEMORY_GB > slurm_memory_mib )); then
    echo "模块 04 配置的内存预算为 $MIRNA_MEMORY_GB GiB，超过 Slurm 分配的 $slurm_memory_mib MiB。" >&2
    return 1
fi
unset slurm_memory_mib
cd "$root"
discovery_python=(mirna_env mirna-core python3)

load_discovery_samples() {
    local manifest sample group replicate fastq clean code
    manifest="$("${discovery_python[@]}" "$root/scripts/project.py" samples --format tsv)" || return
    manifest="${manifest#*$'\n'}"
    samples=(); clean_reads=()
    while IFS=$'\t' read -r sample group replicate fastq clean code; do
        [[ -n "$sample" ]] || continue
        samples+=("$sample")
        [[ "$clean" = /* ]] || clean="$root/$clean"
        clean_reads+=("$clean")
    done <<< "$manifest"
    [[ ${#samples[@]} -gt 0 ]] || { echo "样本清单为空" >&2; return 1; }
}

require_discovery_genome() {
    [[ -n "${MIRNA_GENOME_FASTA:-}" && "$MIRNA_GENOME_FASTA" = /* && -s "$MIRNA_GENOME_FASTA" ]] || {
        echo "请在 config/project.env 配置存在的绝对路径 MIRNA_GENOME_FASTA" >&2; return 1;
    }
}

check_bowtie_index() {
    local prefix="$1" part suffix=ebwt
    [[ ! -s "$prefix.1.ebwtl" ]] || suffix=ebwtl
    for part in 1 2 3 4 rev.1 rev.2; do
        [[ -s "$prefix.$part.$suffix" ]] || { echo "索引缺失：$prefix.$part.$suffix" >&2; return 1; }
    done
    printf '%s\n' "$suffix"
}

# Reuse only the complete 03 index for the currently configured reference.
reference_bowtie_index_suffix() {
    local reference="$root/modules/03_reference/results" part suffix
    require_discovery_genome || return
    [[ "$reference/genome.fa" -ef "$MIRNA_GENOME_FASTA" &&
       -s "$reference/genome.fa.fai" && -s "$reference/index_contigs.txt" ]] || {
        echo "模块 03 的基因组与当前配置不符，或缺少参考检查结果。请先完成模块 03。" >&2
        return 1
    }
    [[ ! -e "$reference/indexes/genome.1.ebwt" || ! -e "$reference/indexes/genome.1.ebwtl" ]] || {
        echo "模块 03 同时存在普通和大索引，请在独立目录完成一套索引。" >&2
        return 1
    }
    suffix="$(check_bowtie_index "$reference/indexes/genome")" || return
    for part in genome.fa.fai indexes/genome.{1,2,3,4,rev.1,rev.2}."$suffix"; do
        [[ ! "$reference/$part" -ot "$MIRNA_GENOME_FASTA" ]] || {
            echo "基因组修改时间晚于模块 03 的索引：$reference/${part}。请先在独立目录重建模块 03。" >&2
            return 1
        }
        [[ ! "$reference/index_contigs.txt" -ot "$reference/$part" ]] || {
            echo "模块 03 的索引检查早于索引文件，请先完成模块 03。" >&2
            return 1
        }
    done
    printf '%s\n' "$suffix"
}
