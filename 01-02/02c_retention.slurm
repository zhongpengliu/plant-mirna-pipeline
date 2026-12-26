#!/usr/bin/env bash
#SBATCH --job-name=srna_02c
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=6
#SBATCH --mem=12G
#SBATCH --time=02:00:00
#SBATCH --output=logs/02c.%j.log
set -euo pipefail
test -f scripts/02c_retention.py || { echo "请从 01-02 目录提交"; exit 1; }
# 逐条核对原始、中间和最终 FASTQ，按样本放行。查看 release.tsv 和 02c_retention/summary.tsv。
test -s 02a_clean/cleaning.tsv
test -s 02b_clean_qc/qc_summary.tsv
pixi run --as-is -e mirna-qc python -B -u scripts/02c_retention.py "$@"
