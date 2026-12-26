#!/usr/bin/env bash
#SBATCH --job-name=srna_02b
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=6
#SBATCH --mem=12G
#SBATCH --time=02:00:00
#SBATCH --output=logs/02b.%j.log
set -euo pipefail
test -f scripts/02b_clean_qc.py || { echo "请从 01-02 目录提交"; exit 1; }
# 仅检查 02a 的 cleandata，核对计数和长度。查看 qc_summary.tsv 和 MultiQC。
test -s 02a_clean/cleaning.tsv
pixi run --as-is -e mirna-qc python -B -u scripts/02b_clean_qc.py
