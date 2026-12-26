#!/usr/bin/env bash
#SBATCH --job-name=m11c
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:15:00
#SBATCH --output=logs/11c.%j.log
set -euo pipefail
# 输入 11b 逐比较关系与 10e。先看 11c/summary.tsv，再查优先级、候选集合和网络。
pixi run --as-is python -B network.py
