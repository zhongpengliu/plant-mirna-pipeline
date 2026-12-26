#!/usr/bin/env bash
#SBATCH --job-name=srna_rfam
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=6G
#SBATCH --time=01:00:00
#SBATCH --output=logs/rfam.%j.log
set -euo pipefail
# 读取带家族标识的 Rfam 子集，查看 rfam/families.tsv 和运行日志。
pixi run --as-is python -B rfam.py
