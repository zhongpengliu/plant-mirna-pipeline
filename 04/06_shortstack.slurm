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
# strucVis 在当前目录生成固定名 rna.ps。每个组合独占新目录，输入保持绝对路径。
genome=$PWD/inputs/genome.fa
(
    cd "$out"
    echo "ShortStack 工作目录 $PWD"
    # ViennaRNA 使用 700 点画布。仅在本次绘图中加宽 PDF 页面，防止边缘碱基被裁掉。
    export GS_OPTIONS="-dDEVICEWIDTHPOINTS=792 -dDEVICEHEIGHTPOINTS=792 -dFIXEDMEDIA"
    pixi run --as-is -e mirna-shortstack ShortStack \
        --genomefile "$genome" --bamfile "${bams[@]}" \
        --threads 24 --dn_mirna --outdir "$out/run"
)
# 即使 ShortStack 返回 0，也逐张核验 Y 簇。失败保留原件，查看同目录核查表。
test -s "$out/run/Results.txt"
test -s "$out/run/Results.gff3"
pixi run --as-is -e mirna-core python -B check_structures.py "$out/run" \
    --report "$out/structure_check.tsv"
