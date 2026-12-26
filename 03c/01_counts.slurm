#!/usr/bin/env bash
#SBATCH --job-name=srna_count
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=48G
#SBATCH --time=02:00:00
#SBATCH --output=logs/counts.%j.log
set -euo pipefail
# 输入 ../01-02/release.tsv 和相应 FASTQ。完成后查看 counts/samples.tsv。
pixi run --as-is python -B -u counts.py
