#!/usr/bin/env bash
#SBATCH --job-name=srna_tref
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:30:00
#SBATCH --output=logs/trna_build.%j.log
set -euo pipefail
# 需 trna.slurm 成功。分级后剪接并处理 CCA，查看 tRNA/summary.tsv 和 loci.tsv。
pixi run --as-is python -B trna.py
