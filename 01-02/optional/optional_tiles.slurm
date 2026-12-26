#!/usr/bin/env bash
#SBATCH --job-name=srna_tiles
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=6
#SBATCH --mem=12G
#SBATCH --time=01:00:00
#SBATCH --output=logs/tiles.%j.log
set -euo pipefail
test -f optional/optional_tiles.py || { echo "请从 01-02 目录提交"; exit 1; }

# 读取与 01a 一致的全量 FASTQ，核对 01a 计数，再按测序来源诊断。只写统计，不剪切。
# 本模块可选。先看 sample_impact.tsv、technical_source_summary.tsv 和 quality_anomaly.tsv。
test -s 01a_raw_qc/raw_qc_summary.tsv
mkdir optional_tiles
pixi run --as-is -e mirna-qc python -B -u optional/optional_tiles.py
