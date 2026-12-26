#!/usr/bin/env bash
#SBATCH --job-name=m07_ref
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:15:00
#SBATCH --output=logs/07a.%j.log
set -euo pipefail
# 05b 序列、06 双臂与窗口 → 07a 序列表、关系表、FASTA。检查 S/L 等级。
pixi run --as-is python -B -u catalog.py
