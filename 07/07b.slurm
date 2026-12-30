#!/usr/bin/env bash
#SBATCH --job-name=m07_count
#SBATCH --cpus-per-task=1
#SBATCH --mem=3G
#SBATCH --time=00:45:00
#SBATCH --output=logs/07b.%j.log
set -euo pipefail
# 扫描 03c 全部计数，按 07a 取数。核对 counts_all.tsv 及其双臂子集 counts.tsv。
pixi run --as-is python -B -u quantify.py
