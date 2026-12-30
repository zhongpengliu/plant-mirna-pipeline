#!/usr/bin/env bash
#SBATCH --job-name=m06_intervals
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=01:00:00
#SBATCH --output=logs/intervals.%j.log
set -euo pipefail
# 可选。核对 04 BAM 和 06b 原区间，比较双臂自身范围与冲突组共同范围。
pixi run --as-is python -B -u check_intervals.py
