#!/usr/bin/env bash
#SBATCH --job-name=m05_windows
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:15:00
#SBATCH --output=logs/05c.%j.log
set -euo pipefail
# 05a 原始前体、05b 双臂和参考基因组 → 05c FASTA 与对应表。只做输入准备。
pixi run --as-is python -B -u windows.py
