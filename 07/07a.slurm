#!/usr/bin/env bash
#SBATCH --job-name=m07_ref
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:15:00
#SBATCH --output=logs/07a.%j.log
set -euo pipefail
# 05a 参考、05b 序列与 06 证据 → 07a/sequence_evidence.tsv。检查分级及无双臂原因。
pixi run --as-is python -B -u catalog.py
