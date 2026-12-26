#!/usr/bin/env bash
#SBATCH --job-name=srna_rcm
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=12
#SBATCH --mem=40G
#SBATCH --time=12:00:00
#SBATCH --output=logs/rrna.%j.log
set -euo pipefail
# 输入为 03a 的核基因组和 Rfam 的 5S、5.8S、真核 SSU、LSU 模型。
# 按各模型的 GA 阈值搜索两条链。检查 rrna_scan/hits.tbl 和 search.txt。
test -s ../03a/01_genome/genome.fa
mkdir rrna_scan
cat models/{RF00001,RF00002,RF01960,RF02543}.cm > rrna_scan/rrna.cm
pixi run --as-is cmstat rrna_scan/rrna.cm
pixi run --as-is cmsearch --cpu 11 --rfam --cut_ga --noali \
    --tblout rrna_scan/hits.tbl -o rrna_scan/search.txt \
    rrna_scan/rrna.cm ../03a/01_genome/genome.fa
grep -q '^# \[ok\]' rrna_scan/hits.tbl
