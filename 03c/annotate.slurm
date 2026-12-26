#!/usr/bin/env bash
#SBATCH --job-name=srna_labels
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=20G
#SBATCH --time=04:00:00
#SBATCH --output=logs/annotate.%j.log
set -euo pipefail
# 连接全部计数与匹配，不做筛除。先查看 annotation/summary.tsv，再查具体序列。
pixi run --as-is python -B -u annotate.py
