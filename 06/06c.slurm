#!/usr/bin/env bash
#SBATCH --job-name=m06_grade
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:40:00
#SBATCH --output=logs/06c.%j.log
set -euo pipefail
# 06b 逐库证据、05b 位点关系和 03b 植物 miRNA 库 → 06c 分级与关注表。
pixi run --as-is python -B -u grade.py
