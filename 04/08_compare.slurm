#!/usr/bin/env bash
#SBATCH --job-name=m04_compare
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=3G
#SBATCH --time=00:25:00
#SBATCH --output=logs/compare.%j.log
set -euo pipefail
# 输入已经逐组核查过的 predictions/。查看 comparison/counts.tsv、changes.tsv 和 overlap.tsv。
pixi run --as-is -e mirna-core python -B -u compare.py "$@"
