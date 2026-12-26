#!/usr/bin/env bash
#SBATCH --job-name=m04_sr
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --mem=176G
#SBATCH --time=06:00:00
#SBATCH --output=logs/sr.%j.log
set -euo pipefail
# 读取 02_collapse 生成的带丰度 FASTA。只运行作者的 miRNA_identification。
out=$(pixi run --as-is -e mirna-core python -B cohort.py srnaminer "$@")
while read -r sample; do
    fasta=$PWD/collapsed/$sample/$sample.fa
    clean=$(awk -v id="$sample" '$1==id {print $3}' inputs/samples.tsv)
    awk -F- -v n="$clean" '/^>/{t+=$NF} END {if(!n || t!=n) exit 1}' "$fasta"
    echo "$fasta" >> "$out/library_list.txt"
done < "$out/libraries.txt"
mkdir "$out/run"
# 官方程序会在 FASTA 旁写 TBtools 索引。各次运行使用独立路径。
ln -s "$PWD/inputs/genome.fa" "$out/genome.fa"
# Bowtie 使用 32 核，后续最多并行 4 个文库。保持 20–24 nt、最大环 300、1 错配、20 个定位。
JAVA_TOOL_OPTIONS="-Xmx32g -XX:+UseSerialGC" pixi run --as-is -e mirna-srnaminer \
    python -B compat/run_srnaminer.py 32 miRNA_identification \
    -g "$out/genome.fa" --index "$PWD/inputs/genome.fa" \
    -i "$out/library_list.txt" --Batch_mode --minLen 20 --maxLen 24 --maxLoopLen 300 \
    -m 1 -l 20 -p 4 -o "$out/run"
# 外部入口可能吞掉子任务错误，故核验每库、最终表和最后一步日志。
raw=$out/run/miRNA_identification
while read -r sample; do
    test -s "$raw/$sample.fa.bowtie.aln.sorted.tab.known.filter"
done < "$out/libraries.txt"
if grep -Fq 'No miRNA is found in all Libs.' "$raw/miRNA_identification.log"; then
    echo '所有库均无候选，保留逐库结果并停止联合比较。' >&2
    exit 2
fi
test -s "$raw/miRNA.gff3"
test -s "$raw/merged.miRNA.list.anno.rename.xls"
grep -F 'miRNAminer Step 8: Establishing a GFF file [Finish]' "$raw/miRNA_identification.log"
