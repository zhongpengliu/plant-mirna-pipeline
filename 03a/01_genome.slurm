#!/usr/bin/env bash
#SBATCH --job-name=srna_ref
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --time=04:00:00
#SBATCH --output=logs/genome.%j.log
set -euo pipefail
# 在 03a 目录提交。输入 genome、可选 TE、备选组装及 Bowtie 1 索引。
# 只做组装核验，结束看 01_genome/summary.tsv 和 genome.fa.fai。
pixi run --as-is python -B -u genome.py
