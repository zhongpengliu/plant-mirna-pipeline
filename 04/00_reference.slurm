#!/usr/bin/env bash
#SBATCH --job-name=m04_ref
#SBATCH --cpus-per-task=4
#SBATCH --mem=6G
#SBATCH --time=01:00:00
#SBATCH --output=logs/reference.%j.log
set -euo pipefail
# 在 04/ 执行。03a/b/c 与 inputs 准备完后可与四预测软件并行。
# 借用 06 同版 Bowtie 和 ViennaRNA。检查 reference/ 中的前体、双臂及未建模原因。
pixi run --manifest-path ../06/pixi.toml --as-is python -B -u reference.py
