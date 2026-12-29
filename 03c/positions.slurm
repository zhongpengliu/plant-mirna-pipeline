#!/usr/bin/env bash
#SBATCH --job-name=srna_positions
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=20G
#SBATCH --time=08:00:00
#SBATCH --output=logs/positions.%j.log
set -euo pipefail
# 核基因组重复多。用一次流式遍历汇总全部位置，避免展开数十亿行临时表。
te_file=$(pixi run --as-is python -B -c 'from pathlib import Path; from evidence import te_path; print(te_path(Path("../03a/01_genome")) or "")')
mkdir positions
pixi run --as-is x86_64-conda-linux-gnu-g++ -O3 -std=c++17 genome.cpp -o positions/count
te=()
if [[ -n "$te_file" ]]; then te=("$te_file"); fi
pixi run --as-is pigz -dc genome/hits.tsv.gz |
    pixi run --as-is ./positions/count counts/reads.fa \
        ../03a/01_genome/genome.fa.fai "${te[@]}" > positions/genome.tsv
# 查看 positions/genome.tsv，末行 ID 要与 counts/reads.fa 一致。
