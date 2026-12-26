#!/usr/bin/env bash
#SBATCH --job-name=m04_collect
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:30:00
#SBATCH --output=logs/collect.%j.log
set -euo pipefail
# 每次只核查一组。查看 predictions/<组合>/counts.tsv 和保留工具、样本及原 ID 的 calls.tsv。
pixi run --as-is -e mirna-core python -B -u collect.py "$@"
