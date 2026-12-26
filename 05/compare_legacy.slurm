#!/usr/bin/env bash
#SBATCH --job-name=m05_legacy
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:10:00
#SBATCH --output=logs/compare.%j.log
set -euo pipefail
# 可选。唯一参数是旧版 05 的 results_v3 目录。查看 comparison/counts.tsv。
pixi run --as-is python -B -u legacy.py "$1"
