#!/usr/bin/env bash
#SBATCH --job-name=m10d
#SBATCH --cpus-per-task=1
#SBATCH --mem=24G
#SBATCH --time=01:00:00
#SBATCH --output=logs/10d.%j.log
set -euo pipefail
# 所有文库完成 10c 后每库单独提交。先查 10d/文库名/mapping.tsv 与 endpoints.tsv。
pixi run --as-is python -B locate.py "$1"
