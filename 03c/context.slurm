#!/usr/bin/env bash
#SBATCH --job-name=srna_context
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=18G
#SBATCH --time=01:00:00
#SBATCH --output=logs/context.%j.log
set -euo pipefail
# 输入 panel_map、03a 及 03b。核对坐标与参考序列。查看 context/ 下三张表。
pixi run --as-is python -B -u context.py
