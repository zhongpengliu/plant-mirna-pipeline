#!/usr/bin/env bash
#SBATCH --job-name=srna_02a
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=6
#SBATCH --mem=12G
#SBATCH --time=02:00:00
#SBATCH --output=logs/02a.%j.log
set -euo pipefail
test -f scripts/02a_clean.py || { echo "请从 01-02 目录提交"; exit 1; }
# 只做清洗。保留仅剪接头的 FASTQ 和最终 cleandata，完成后查看 cleaning.tsv。
test -s 01a_raw_qc/raw_qc_summary.tsv
test -s 01b_validation/adapters.tsv
pixi run --as-is -e mirna-qc python -B -u scripts/02a_clean.py
