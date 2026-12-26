#!/usr/bin/env bash
#SBATCH --job-name=m12a
#SBATCH --cpus-per-task=1
#SBATCH --mem=6G
#SBATCH --time=00:20:00
#SBATCH --output=logs/12a.%j.log
set -euo pipefail
# 汇总独立关系、位置和富集驱动序列，查看 12a/primary_pairs.tsv、observed_sites.tsv、term_drivers.tsv。
pixi run --as-is python -B summarize.py
