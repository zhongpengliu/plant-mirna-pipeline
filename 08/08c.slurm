#!/usr/bin/env bash
#SBATCH --job-name=m08c
#SBATCH --cpus-per-task=1
#SBATCH --mem=5G
#SBATCH --time=00:20:00
#SBATCH --output=logs/08c.%j.log
set -euo pipefail
# 08a 整数矩阵和 08b 因子。查看 08c/summary.tsv、两层重点列表及 Cook 矩阵。
pixi run --as-is Rscript --vanilla differential.R
