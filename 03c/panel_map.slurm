#!/usr/bin/env bash
#SBATCH --job-name=srna_panel
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=18G
#SBATCH --time=01:00:00
#SBATCH --output=logs/panel.%j.log
set -euo pipefail
# 单独比对 03b 的整份重叠表，包括未表达、长度范围外的参考，不加入样本 reads。
mkdir panel_map
pixi run --as-is bowtie -f -v 0 -a -p 4 --suppress 5,6,7,8 \
    -x ../03a/01_genome/genome recount/shared.fa > panel_map/genome.tsv
pixi run --as-is bowtie -f -v 0 -a -p 4 --suppress 5,6,7,8 \
    -x index/reference recount/shared.fa > panel_map/ncrna.tsv
# 查看日志，结果为无表头的 Bowtie 前四列。没有重叠序列时跳过本作业。
