#!/usr/bin/env bash
#SBATCH --job-name=srna_families
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=12G
#SBATCH --time=04:00:00
#SBATCH --output=logs/families.%j.log
set -euo pipefail
# 数量很大的 Rfam 匹配按方向与家族汇总。本物种参考保留每个匹配位置。
mkdir families
pixi run --as-is x86_64-conda-linux-gnu-g++ -O3 -std=c++17 families.cpp -o families/group
pixi run --as-is pigz -dc ncrna/hits.tsv.gz |
    pixi run --as-is ./families/group > families/hits.tsv 2> families/total.log
# 总位置数应与 ncrna/bowtie.log 相符。后续按序列编号连接，不能按行号连接。
tail -1 families/total.log
