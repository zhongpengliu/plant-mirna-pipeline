#!/usr/bin/env bash
#SBATCH --job-name=m08e
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:15:00
#SBATCH --output=logs/08e.%j.log
set -euo pipefail
# 汇总 08b 至 08d，查看 08e/stability.tsv、summary.tsv 以及 PNG 图。
pixi run --as-is Rscript --vanilla summarize.R
