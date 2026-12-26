#!/usr/bin/env bash
#SBATCH --job-name=m08d
#SBATCH --cpus-per-task=1
#SBATCH --mem=6G
#SBATCH --time=00:30:00
#SBATCH --output=logs/08d.%j.log
set -euo pipefail
# 可选参数为待核查的组名。每次留出一个文库，另比较 Clean 深度。查看 08d/summary.tsv。
pixi run --as-is Rscript --vanilla sensitivity.R "$@"
