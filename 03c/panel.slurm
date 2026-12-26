#!/usr/bin/env bash
#SBATCH --job-name=srna_shared
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=3G
#SBATCH --time=00:30:00
#SBATCH --output=logs/shared.%j.log
set -euo pipefail
# 复核已完成的 annotation、recount 和 context。查看 panel/shared.tsv 和 added.tsv 后停止。
pixi run --as-is python -B -u panel.py
