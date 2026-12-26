#!/usr/bin/env bash
#SBATCH --job-name=m10b
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=01:30:00
#SBATCH --output=logs/10b.%j.log
set -euo pipefail
# 输入 10a 单库及 10b_index。保留全部正向零错配位置，按标签聚集，查看 summary.tsv 和比对日志。
pixi run --as-is python -B tags.py "$1"
out="10b/$1"
pixi run --as-is bowtie -f -v 0 -a --norc -p 6 10b_index/transcripts "$out/tags.fa" |
    LC_ALL=C sort -k1,1 --parallel=2 -S 2G -T "$out" > "$out/hits.bwt"
test -s "$out/hits.bwt"
