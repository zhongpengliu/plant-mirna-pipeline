#!/usr/bin/env bash
#SBATCH --job-name=srna_01a
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=6
#SBATCH --mem=12G
#SBATCH --time=01:00:00
#SBATCH --output=logs/01a.%j.log
set -euo pipefail
test -f scripts/01a_raw_qc.py && test -f library_profile.toml || { echo "请从 01-02 目录提交"; exit 1; }

# 原始文件见 samples.tsv 与 library_profile.toml。完成后看 01a_raw_qc/raw_qc_summary.tsv 及 phred.tsv。
pixi run --as-is -e mirna-qc python -B -u scripts/01a_raw_qc.py
