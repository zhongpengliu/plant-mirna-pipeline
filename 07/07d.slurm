#!/usr/bin/env bash
#SBATCH --job-name=m07_repeats
#SBATCH --cpus-per-task=1
#SBATCH --mem=3G
#SBATCH --time=00:35:00
#SBATCH --output=logs/07d.%j.log
set -euo pipefail
# 03a 的重复注释和可选家族库 → 07d。核对两臂覆盖，查看 report.html 和 duplex.tsv。
pixi run --as-is python -B -u repeats.py
