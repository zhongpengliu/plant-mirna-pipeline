#!/usr/bin/env bash
#SBATCH --job-name=m11a
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:15:00
#SBATCH --output=logs/11a.%j.log
set -euo pipefail
# 读取 source/ 的兼容基因与注释表，查看 11a/coverage.tsv。
pixi run --as-is python -B annotate_genes.py
