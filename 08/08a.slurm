#!/usr/bin/env bash
#SBATCH --job-name=m08a
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:10:00
#SBATCH --output=logs/08a.%j.log
set -euo pipefail
# 07 原始整数矩阵，至少最小组规模的样本达到 5。查看 08a/eligibility.tsv。
pixi run --as-is Rscript --vanilla prepare.R
