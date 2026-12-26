#!/usr/bin/env bash
#SBATCH --job-name=m08g
#SBATCH --cpus-per-task=1
#SBATCH --mem=6G
#SBATCH --time=00:15:00
#SBATCH --output=logs/08g.%j.log
set -euo pipefail
# 08d 与两项 08f 完成后单独运行。核对 normalization/stability.tsv，再按需提交 09d。
pixi run --as-is Rscript --vanilla stability.R
