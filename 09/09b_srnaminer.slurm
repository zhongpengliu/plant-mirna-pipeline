#!/usr/bin/env bash
#SBATCH --job-name=m09b_srnaminer
#SBATCH --cpus-per-task=1
#SBATCH --mem=96G
#SBATCH --time=04:00:00
#SBATCH --output=logs/09b_srnaminer.%j.log
set -euo pipefail
# Java 会在 FASTA 旁写索引，必须使用独立副本。查看 tool.log 和 targets.raw.tsv。
test -s 09a/summary.tsv
test -x fasta36/bin/fasta36 || { echo '请先在 09 执行 build_fasta36.sh' >&2; exit 1; }
mkdir 09b_srnaminer
cp 09a/mature.fa 09a/transcripts.fa 09b_srnaminer/
pixi run --as-is -e mirna-srnaminer python -B run_java.py
mv 09b_srnaminer/targets.partial 09b_srnaminer/targets.raw.tsv
