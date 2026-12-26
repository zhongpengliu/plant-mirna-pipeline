#!/usr/bin/env bash
#SBATCH --job-name=m04_input
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=3
#SBATCH --mem=6G
#SBATCH --time=01:00:00
#SBATCH --output=logs/input.%j.log
set -euo pipefail
# 只准备放行样本和参考索引。完成后检查 inputs/samples.tsv。
pixi run --as-is -e mirna-core python -B -u prepare.py
