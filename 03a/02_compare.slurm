#!/usr/bin/env bash
#SBATCH --job-name=srna_gff
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=36G
#SBATCH --time=01:00:00
#SBATCH --output=logs/compare.%j.log
set -euo pipefail
# 在 03a 目录提交。读取 01_genome 和 reference.toml 的注释，不读 FASTQ。
# 比较结束查看 02_compare/versions.tsv、pairs.tsv、changes.tsv。
pixi run --as-is python -B -u compare.py
