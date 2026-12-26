#!/usr/bin/env bash
#SBATCH --job-name=srna_rref
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=6G
#SBATCH --time=00:30:00
#SBATCH --output=logs/rrna_build.%j.log
set -euo pipefail
# 需 rrna.slurm 和 rrna_hmm.slurm 成功。查看 rRNA/summary.tsv 和 loci.tsv。
pixi run --as-is python -B rrna.py
