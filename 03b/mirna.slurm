#!/usr/bin/env bash
#SBATCH --job-name=srna_mirlib
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=6G
#SBATCH --time=00:45:00
#SBATCH --output=logs/mirna.%j.log
set -euo pipefail
# 读取 database.toml 中的 miRBase 和 PmiREN，查看 miRNA/summary.tsv 和 issues.tsv。
pixi run --as-is python -B mirna.py
