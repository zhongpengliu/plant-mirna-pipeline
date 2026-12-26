#!/usr/bin/env bash
#SBATCH --job-name=srna_compare
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=4G
#SBATCH --time=01:00:00
#SBATCH --output=logs/compare.%j.log
set -euo pipefail
# 输入 counts，可选 near。查看 comparison/rates.tsv、focus.tsv 和 profiles.tsv。
pixi run --as-is python -B compare.py
