#!/usr/bin/env bash
#SBATCH --job-name=m08f
#SBATCH --cpus-per-task=1
#SBATCH --mem=6G
#SBATCH --time=00:40:00
#SBATCH --output=logs/08f.%j.log
set -euo pipefail
# 独立选 samples 或 references。检查对应 08f_samples 或 08f_references 目录的 summary.tsv 和 factors.tsv。
pixi run --as-is Rscript --vanilla influence.R "$@"
