#!/usr/bin/env bash
#SBATCH --job-name=m06_evidence
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=02:00:00
#SBATCH --output=logs/06b.%j.log
set -euo pipefail
# 核验 06a、05b 和 04 两种比对在逐库和逐位点上的支持。查看 06b/ 各表。
pixi run --as-is python -B check_plots.py 06a
pixi run --as-is python -B -u processing.py
