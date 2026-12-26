#!/usr/bin/env bash
#SBATCH --job-name=m09d
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:15:00
#SBATCH --output=logs/09d.%j.log
set -euo pipefail
# 输入 09c 及已冻结的 08 结果。检查 09d/summary.tsv 和 priority.tsv，至此结束。
pixi run --as-is python -B annotate.py
