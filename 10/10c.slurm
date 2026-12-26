#!/usr/bin/env bash
#SBATCH --job-name=m10c
#SBATCH --cpus-per-task=16
#SBATCH --mem=128G
#SBATCH --time=02:00:00
#SBATCH --output=logs/10c.%j.log
set -euo pipefail
# 每份降解组独立搜索全部成熟序列。检查 10c/文库名/summary.tsv 及 official 下的 CSV。
pixi run --as-is python -B search.py "$1"
