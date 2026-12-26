#!/usr/bin/env bash
#SBATCH --job-name=srna_compare
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=01:00:00
#SBATCH --output=logs/compare.%j.log
set -euo pipefail
# 可选回归。只读两版结果，核对共同指标和 FASTQ 全文。只写 02_compare/。
test -s 02c_retention/summary.tsv && test -s release.tsv
pixi run --as-is -e mirna-qc python -B -u optional/compare.py "${1:?请给出旧版目录，例如 ../baseline/01-02}"
