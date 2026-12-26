#!/usr/bin/env bash
#SBATCH --job-name=m07_audit
#SBATCH --cpus-per-task=1
#SBATCH --mem=3G
#SBATCH --time=00:20:00
#SBATCH --output=logs/07c.%j.log
set -euo pipefail
# 07a、07b 对照 05b 及 06b 逐库读数。查看 07c/summary.tsv 与离线报告。
pixi run --as-is python -B -u audit.py
