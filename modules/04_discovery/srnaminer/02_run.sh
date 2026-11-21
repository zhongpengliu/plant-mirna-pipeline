#!/usr/bin/env bash
# 目的：调用官方 miRNA_identification，逐文库发现并由作者程序合并候选。
# 输入：01 的基因组链接、Bowtie 索引前缀、计数 FASTA 的绝对路径列表。
# 输出：results/run/miRNA_identification/ 下的原始表格、GFF、逐文库结果及日志。
# 不使用 One_step，不再次剪接头；不补 10 nt，不调用 miRScore，不改 05/06。
set -euo pipefail

here="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
source "$here/../lib/discovery.sh"
source "$here/resources.sh"
require_discovery_genome
load_discovery_samples
srnaminer_resources "${#samples[@]}"
[[ -f "$here/inputs/prepare.done" ]] || { echo "请先完成 01_prepare.sh。" >&2; exit 1; }
[[ ! -e "$here/results/run" ]] || { echo "results/run 已存在，拒绝重跑或覆盖；请先保留现场。" >&2; exit 1; }
index="$(< "$here/inputs/bowtie_index.txt")"
libraries=()
while IFS= read -r fasta; do libraries+=("$fasta"); done < "$here/inputs/library_list.txt"
[[ ${#libraries[@]} -eq ${#samples[@]} ]] || { echo "输入文库数与样本清单不一致。" >&2; exit 1; }
for i in "${!samples[@]}"; do
    [[ "${libraries[$i]}" == "$here/inputs/reads/${samples[$i]}.fa" ]] || { echo "输入文库与当前样本清单不一致。" >&2; exit 1; }
done
[[ -s "$here/inputs/genome.fa" && "$index" = /* ]] || { echo "基因组或索引路径异常。" >&2; exit 1; }
for fasta in "${libraries[@]}"; do
    [[ "$fasta" = /* && -s "$fasta" ]] || { echo "缺少计数 FASTA：$fasta" >&2; exit 1; }
done

mkdir -p "$here/logs" "$here/results/run"
exec > >(tee "$here/logs/02_run.log") 2>&1
trap 'echo "02 未正常完成；原始文件和日志已保留，不要当作完整预测结果。" >&2' ERR
mirna_env_list mirna-srnaminer --json > "$here/logs/02_packages.json"
echo "复用 Bowtie 索引：$index"
echo "运行参数：miRNA 20–24 nt，loop ≤300 nt，错配 ≤1，最佳层命中数 ≤20。"
echo "sRNAminer：Bowtie 每库 ${srnaminer_threads} 线程，后续最多同时处理 ${srnaminer_jobs}/${#libraries[@]} 库。"
echo "任务内存预算：含堆外/子程序余量估算 ${srnaminer_budget_gb}/${MIRNA_MEMORY_GB} GiB；不是 RSS 硬限制。"
df -h "$here"

# 给官方 Bowtie 调用单独传线程，作者的 -p 控制后续各阶段的并发库数。
# --maxLen 24 是本项目显式选择，作者默认 22；其余生物学参数沿用作者默认。
JAVA_TOOL_OPTIONS="$srnaminer_java_options" mirna_env mirna-srnaminer \
    python -B "$here/run_srnaminer.py" "$srnaminer_threads" miRNA_identification \
    -g "$here/inputs/genome.fa" --index "$index" \
    -i "$here/inputs/library_list.txt" --Batch_mode \
    --minLen 20 --maxLen 24 --maxLoopLen 300 -m 1 -l 20 -p "$srnaminer_jobs" \
    -o "$here/results/run"

# 作者 wrapper 的退出码可能掩盖内部错误，因此核对每个文库和最后一步的实际产物。
raw="$here/results/run/miRNA_identification"
for fasta in "${libraries[@]}"; do
    [[ -s "$raw/$(basename -- "$fasta").bowtie.aln.sorted.tab.known.filter" ]] || { echo "缺少某文库的筛选结果：$fasta" >&2; exit 1; }
done
if grep -Fq 'No miRNA is found in all Libs.' "$raw/miRNA_identification.log"; then
    echo "官方程序报告所有文库均为零候选；保留逐库表与日志，不伪造合并结果。" >&2
    exit 2
fi
for file in merged.miRNA.list.anno.rename.xls miRNA.gff3; do
    [[ -s "$raw/$file" ]] || { echo "缺少最终原始结果：$raw/$file" >&2; exit 1; }
done
grep -Fq 'miRNAminer Step 8: Establishing a GFF file [Finish]' "$raw/miRNA_identification.log"
touch "$here/results/run/complete.done"
echo "02 完成：官方预测输出完整；下一步运行 03_collect.py。"
