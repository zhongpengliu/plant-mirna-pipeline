#!/usr/bin/env bash
#SBATCH --job-name=m07_count
#SBATCH --cpus-per-task=1
#SBATCH --mem=3G
#SBATCH --time=00:45:00
#SBATCH --output=logs/07b.%j.log
set -euo pipefail
# 扫描 03c 的全部计数行，按 07a 的序列提取。查看 07b/counts.tsv 和 rpm.tsv。
pixi run --as-is python -B -u quantify.py
