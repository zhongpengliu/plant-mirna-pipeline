#!/usr/bin/env bash
#SBATCH --job-name=m12b
#SBATCH --cpus-per-task=1
#SBATCH --mem=6G
#SBATCH --time=00:15:00
#SBATCH --output=logs/12b.%j.log
set -euo pipefail
# 12a 完成后单独提交，输出离线 report.html。
pixi run --as-is python -B build.py
