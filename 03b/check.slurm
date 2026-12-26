#!/usr/bin/env bash
#SBATCH --job-name=srna_dbcheck
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=6G
#SBATCH --time=01:00:00
#SBATCH --output=logs/check.%j.log
set -euo pipefail
# 核对已完成的参考。准备了叶绿体时提交 sbatch check.slurm --plastid。
# 查看 check/databases.tsv、summary.tsv 和 overlaps.tsv.gz，然后停止。
pixi run --as-is python -B -u check.py "$@"
