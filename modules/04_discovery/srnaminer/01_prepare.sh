#!/usr/bin/env bash
# 目的：逐样本把清单内 clean FASTQ 折叠为 sRNAminer 的计数 FASTA。
# 输入：模块 02 的 clean FASTQ、配置中的基因组、模块 03 的 Bowtie 索引。
# 输出：inputs/reads/*.fa、libraries.tsv、library_list.txt、collapse_stats.tsv、genome.fa 链接。
# 使用官方 Java 转换器；不去接头、不处理 UMI、不补侧翼、不进行 miRNA 预测。
set -euo pipefail

here="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
source "$here/../lib/discovery.sh"
source "$here/resources.sh"
require_discovery_genome
load_discovery_samples
srnaminer_resources "${#samples[@]}"
echo "01 的 FASTQ 折叠最多同时处理 $srnaminer_jobs 个文库；每库有独立的临时目录和日志。"
index="$root/modules/03_reference/results/indexes/genome"

# 作者的 Python wrapper 会拼接 shell 命令；项目路径不能含空格或 shell 特殊字符。
[[ "$root" =~ ^/[A-Za-z0-9_./-]+$ ]] || { echo "项目路径含作者程序不支持的字符：$root" >&2; exit 1; }
[[ "$MIRNA_GENOME_FASTA" = /* && -s "$MIRNA_GENOME_FASTA" ]] || { echo "基因组必须是存在的绝对路径。" >&2; exit 1; }
[[ ! -e "$here/inputs" ]] || { echo "inputs 已存在，拒绝覆盖；若上次失败，请先保留现场。" >&2; exit 1; }
for fastq in "${clean_reads[@]}"; do
    [[ -s "$fastq" ]] || { echo "缺少 clean FASTQ：$fastq" >&2; exit 1; }
done
suffix=ebwt
[[ ! -s "$index.1.ebwtl" ]] || suffix=ebwtl
for part in 1 2 3 4 rev.1 rev.2; do
    [[ -s "$index.$part.$suffix" ]] || { echo "缺少模块 03 的 Bowtie 索引：$index.$part.$suffix" >&2; exit 1; }
done
jar="$(mirna_env mirna-srnaminer python -c 'from pathlib import Path; import sRNAminer.sRNAminer as app; print(Path(app.__file__).parent / "scripts/sRNAminer.jar")')"
[[ -s "$jar" ]] || { echo "环境内缺少官方 sRNAminer.jar。" >&2; exit 1; }

mkdir -p "$here/inputs/reads" "$here/inputs/tmp" "$here/logs"
exec > >(tee "$here/logs/01_prepare.log") 2>&1
"${discovery_python[@]}" - "$MIRNA_GENOME_FASTA" "$here/inputs/genome.fa" "$root" <<'PY'
import os, sys
from pathlib import Path
target, link, root = map(Path, sys.argv[1:])
target = target.resolve()
link.symlink_to(os.path.relpath(target, link.parent) if target.is_relative_to(root.resolve()) else target)
PY
printf '%s\n' "$index" > "$here/inputs/bowtie_index.txt"
printf 'sample\tclean_fastq\tcollapsed_fasta\n' > "$here/inputs/libraries.tsv"
printf 'sample\tunique_sequences\ttotal_reads\n' > "$here/inputs/collapse_stats.tsv"

wait_for_collapses() {
    local job failed=0
    for job in "${!collapse_pids[@]}"; do
        if ! wait "${collapse_pids[$job]}"; then
            echo "折叠失败：${batch_samples[$job]}；日志：$here/logs/01_${batch_samples[$job]}.log" >&2
            failed=1
        fi
    done
    return "$failed"
}

# 每批使用已核验的 CPU/内存上限。批内任一文库失败时，等待本批退出后停止。
collapse_pids=()
batch_samples=()
for i in "${!samples[@]}"; do
    sample="${samples[$i]}"
    fastq="${clean_reads[$i]}"
    fasta="$here/inputs/reads/${sample}.fa"
    echo "折叠样本：$sample；日志：$here/logs/01_${sample}.log"
    (
        mkdir "$here/inputs/tmp/$sample"
        # 官方类直接读取 gzip FASTQ；--outCollaspedFa 是作者参数的原始拼写。
        JAVA_TOOL_OPTIONS="$srnaminer_java_options" mirna_env mirna-srnaminer java -cp "$jar" \
            biocjava.sRNA.Tools.sRNAseqCollasper --inFx "$fastq" --outCollaspedFa "$fasta" \
            --tmpDir "$here/inputs/tmp/$sample"
    ) > "$here/logs/01_${sample}.log" 2>&1 &
    collapse_pids+=("$!")
    batch_samples+=("$sample")
    if (( ${#collapse_pids[@]} == srnaminer_jobs || i == ${#samples[@]} - 1 )); then
        wait_for_collapses
        collapse_pids=()
        batch_samples=()
    fi
done

# 并行完成后按样本表顺序核对 FASTA 并写出清单。
for i in "${!samples[@]}"; do
    sample="${samples[$i]}"
    fastq="${clean_reads[$i]}"
    fasta="$here/inputs/reads/${sample}.fa"
    # 官方标题形如 >2-15：2 是序列编号，15 是该序列的 reads 次数。
    awk -F '-' -v sample="$sample" '
        /^>/ {if (pending || $0 !~ /^>[0-9]+-[0-9]+$/ || $NF<1) exit 1; n++; reads+=$NF; pending=1; next}
        {if (!pending || $0 !~ /^[ACGTURYSWKMBDHVNacgturyswkmbdhvn]+$/) exit 1; pending=0}
        END {if (!n || pending) exit 1; printf "%s\t%d\t%.0f\n", sample,n,reads}
    ' "$fasta" >> "$here/inputs/collapse_stats.tsv"
    printf '%s\t%s\t%s\n' "$sample" "$fastq" "$fasta" >> "$here/inputs/libraries.tsv"
    printf '%s\n' "$fasta" >> "$here/inputs/library_list.txt"
done
touch "$here/inputs/prepare.done"
cat "$here/inputs/collapse_stats.tsv"
echo "01 完成：${#samples[@]} 份计数 FASTA 已准备；下一步运行 02_run.sh。"
