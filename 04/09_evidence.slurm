#!/usr/bin/env bash
#SBATCH --job-name=m04_evidence
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:40:00
#SBATCH --output=logs/evidence.%j.log
set -euo pipefail
# 输入 comparison/arm_sequence.tsv 和 03c 来源表。05b 需要 evidence/sequence_reads.tsv。
pixi run --as-is -e mirna-core python -B -u evidence.py "$@"
