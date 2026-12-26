#!/usr/bin/env bash
#SBATCH --job-name=m04_ssmap
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=48G
#SBATCH --time=03:00:00
#SBATCH --output=logs/ssmap.%A_%a.log
set -euo pipefail
# ShortStack 逐库独立比对一次。主分析和留一对照复用相同 BAM，避免多重定位再抽样。
read -r sample group clean < <(awk -v n="$SLURM_ARRAY_TASK_ID" 'NR==n+1 && n>0' inputs/samples.tsv)
out=$PWD/shortstack/aligned/$sample
mkdir -p shortstack/aligned
test ! -e "$out" || { echo "目录已存在 $out" >&2; exit 1; }
pixi run --as-is -e mirna-shortstack ShortStack \
    --genomefile "$PWD/inputs/genome.fa" --readfile "$PWD/inputs/reads/${sample}_trimmed.fq" \
    --threads 16 --align_only --outdir "$out"
bam=$out/${sample}_trimmed_condensed.bam
pixi run --as-is -e mirna-core samtools quickcheck -v "$bam"
test -s "$bam.csi"
# 查看 alignment_details.tsv，核对下游以 XW 恢复的 reads 数。
cat "$out/alignment_details.tsv"
