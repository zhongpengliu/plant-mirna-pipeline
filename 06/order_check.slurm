#!/usr/bin/env bash
#SBATCH --job-name=m06_ordercheck
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:20:00
#SBATCH --output=logs/order_check.%j.log
set -euo pipefail
# 需先完成 06c 与 optional/order.slurm。只输出顺序敏感性标记，原等级不变。
pixi run --as-is python -B check_plots.py optional/order
pixi run --as-is python -B -u order_check.py
