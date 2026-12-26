#!/usr/bin/env bash
#SBATCH --job-name=srna_recount
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=01:00:00
#SBATCH --output=logs/recount.%j.log
set -euo pipefail
# 本批交叉核验。四行式 FASTQ 独立扫描，查看 recount/counts.tsv。
pixi run --as-is python -B -u recount.py
