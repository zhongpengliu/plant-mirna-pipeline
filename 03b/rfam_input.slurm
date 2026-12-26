#!/usr/bin/env bash
#SBATCH --job-name=rfam_merge
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=02:00:00
#SBATCH --output=logs/rfam_merge.%j.log
set -euo pipefail
# 仅在缺少去重 Rfam 输入时运行。先 select 并备齐各家族 FASTA，合并后核对 database.toml 中的 fasta。
pixi run --as-is python -B rfam_input.py merge
