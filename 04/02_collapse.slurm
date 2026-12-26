#!/usr/bin/env bash
#SBATCH --job-name=m04_collapse
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=40G
#SBATCH --time=01:00:00
#SBATCH --output=logs/collapse.%A_%a.log
set -euo pipefail
# sRNAminer 原生合并完全相同的 reads 并保留丰度。每个数组任务只处理一个文库。
read -r sample group clean < <(awk -v n="$SLURM_ARRAY_TASK_ID" 'NR==n+1 && n>0' inputs/samples.tsv)
dir=$PWD/collapsed/$sample
mkdir -p collapsed
mkdir "$dir" "$dir/tmp"
jar=$PWD/.pixi/envs/mirna-srnaminer/lib/python3.10/site-packages/sRNAminer/scripts/sRNAminer.jar
pixi run --as-is -e mirna-srnaminer java -Xmx32g -XX:+UseSerialGC \
    -cp "$jar" biocjava.sRNA.Tools.sRNAseqCollasper \
    --inFx "$PWD/inputs/reads/${sample}_trimmed.fq" --outCollaspedFa "$dir/$sample.fa" --tmpDir "$dir/tmp"
# 标题形如 >2-15。总丰度必须与放行表完全一致。
awk -F- -v n="$clean" '/^>/{t+=$NF; u++} END {print "unique",u,"reads",t; if (t!=n) exit 1}' "$dir/$sample.fa"
