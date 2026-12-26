#!/usr/bin/env bash
#SBATCH --job-name=m09a
#SBATCH --cpus-per-task=1
#SBATCH --mem=10G
#SBATCH --time=00:25:00
#SBATCH --output=logs/09a.%j.log
set -euo pipefail
# 读取 03a、07a、08a，检查 09a/summary.tsv 和编号表。
pixi run --as-is python -B prepare.py
