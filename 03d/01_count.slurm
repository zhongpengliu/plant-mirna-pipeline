#!/usr/bin/env bash
#SBATCH --job-name=srna_sourcecount
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=3
#SBATCH --mem=14G
#SBATCH --time=02:00:00
#SBATCH --output=logs/sourcecount.%j.log
set -euo pipefail
# 读取 03c 来源表和 01–02 放行 FASTQ。完成后核对 counts/source.tsv 及 audit.tsv。
pixi run --as-is python -B -u count_sources.py "$@"
