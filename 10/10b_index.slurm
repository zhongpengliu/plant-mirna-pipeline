#!/usr/bin/env bash
#SBATCH --job-name=m10bi
#SBATCH --cpus-per-task=6
#SBATCH --mem=12G
#SBATCH --time=00:45:00
#SBATCH --output=logs/10bi.%j.log
set -euo pipefail
# 只用本版完整转录本建索引，查看 10b_index 下的索引文件。
mkdir 10b_index
pixi run --as-is bowtie-build --threads 6 ../09/09a/transcripts.fa 10b_index/transcripts
