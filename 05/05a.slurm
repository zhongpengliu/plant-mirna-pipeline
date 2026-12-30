#!/usr/bin/env bash
#SBATCH --job-name=m05_sources
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:15:00
#SBATCH --output=logs/05a.%j.log
set -euo pipefail
# 读取 04 主分析及 03a 核基因组。完成后查看 05a/sources.tsv。
pixi run --as-is python -B -u sources.py "$@"
