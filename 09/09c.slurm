#!/usr/bin/env bash
#SBATCH --job-name=m09c
#SBATCH --cpus-per-task=1
#SBATCH --mem=12G
#SBATCH --time=00:30:00
#SBATCH --output=logs/09c.%j.log
set -euo pipefail
# 三项 09b 均结束后独立提交。查看 09c/ 下各软件比对、位点、共享键和基因对。
pixi run --as-is python -B integrate.py
