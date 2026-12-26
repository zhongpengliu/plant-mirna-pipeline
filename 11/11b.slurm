#!/usr/bin/env bash
#SBATCH --job-name=m11b
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:30:00
#SBATCH --output=logs/11b.%j.log
set -euo pipefail
# 读取 09d、10e、11a。检查 11b/summary.tsv 的背景、注释损失和检验规模。
pixi run --as-is python -B enrich.py
