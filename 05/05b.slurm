#!/usr/bin/env bash
#SBATCH --job-name=m05_integrate
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:20:00
#SBATCH --output=logs/05b.%j.log
set -euo pipefail
# 读取 05a 来源、04 精确序列丰度和可选 TE.gff，查看 05b 的四张表。
pixi run --as-is python -B -u integrate.py
