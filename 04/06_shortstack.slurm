#!/usr/bin/env bash
#SBATCH --job-name=m04_ss
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=24
#SBATCH --mem=92G
#SBATCH --time=06:00:00
#SBATCH --output=logs/ss.%j.log
set -euo pipefail
# 对本次入选文库重新合并、聚类并从头发现候选。所有组合共享 03_align 的独立单库比对。
out=$(pixi run --as-is -e mirna-core python -B cohort.py shortstack "$@")
bams=()
while read -r sample; do
    bam=$PWD/shortstack/aligned/$sample/${sample}_trimmed_condensed.bam
    test -s "$bam.csi"
    bams+=("$bam")
done < "$out/libraries.txt"
# ShortStack 会为单个输入重建索引，单样本时使用副本保护共享输入。
if [[ ${#bams[@]} == 1 ]]; then
    cp "${bams[0]}" "$out/"
    bams=("$out/${bams[0]##*/}")
fi
pixi run --as-is -e mirna-core samtools quickcheck -v "${bams[@]}"
pixi run --as-is -e mirna-shortstack ShortStack \
    --genomefile "$PWD/inputs/genome.fa" --bamfile "${bams[@]}" \
    --threads 24 --dn_mirna --outdir "$out/run"
# 只统计明确标为 Y 的位点。不要用所有 small RNA 簇数替代 miRNA 候选数。
test -s "$out/run/Results.txt"
test -s "$out/run/Results.gff3"
awk -F '\t' '$NF=="Y"{n++} END{print "MIRNA=Y",n+0}' "$out/run/Results.txt"
