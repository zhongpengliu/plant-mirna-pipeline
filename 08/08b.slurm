#!/usr/bin/env bash
#SBATCH --job-name=m08b
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:10:00
#SBATCH --output=logs/08b.%j.log
set -euo pipefail
# 08a 入选的 S1 估计因子，两层共用。查看 08b/size_factors.tsv 和 pca.tsv。
pixi run --as-is Rscript --vanilla normalize.R
