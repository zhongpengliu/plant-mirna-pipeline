#!/usr/bin/env bash
#SBATCH --job-name=m10a
#SBATCH --cpus-per-task=6
#SBATCH --mem=12G
#SBATCH --time=01:00:00
#SBATCH --output=logs/10a.%j.log
set -euo pipefail
# sbatch 10a.slurm 文库名。查看 10a/文库名/summary.tsv、FastQC 及 fastp 报告。
pixi run --as-is -e qc python -B qc.py "$1"
