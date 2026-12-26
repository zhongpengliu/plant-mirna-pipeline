#!/usr/bin/env bash
#SBATCH --job-name=m10e
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:45:00
#SBATCH --output=logs/10e.%j.log
set -euo pipefail
# 全部文库 10d 完成后。核对 10e/summary.tsv、degradome_evidence.tsv、cleavage_sites.tsv。
pixi run --as-is python -B integrate_degradome.py
