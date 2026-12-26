#!/usr/bin/env bash
#SBATCH --job-name=srna_near
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=00:45:00
#SBATCH --output=logs/near.%j.log
set -euo pipefail
# 可选。只用 counts/animal.fa，核查与核基因组、其他 RNA 及植物成熟体/星形链相差至多一处的读段，见 near/evidence.tsv。
mkdir near
if [[ ! -s counts/animal.fa ]]; then
    echo "本批没有待复核的动物候选序列"
    exit 0
fi
# 每种序列只问有没有匹配。保留第一条最佳位置及无匹配记录，原查询表不变。
pixi run --as-is bowtie -f -v 1 -k 1 --best -p 4 --un near/genome_miss.fa \
    -x ../03a/01_genome/genome counts/animal.fa near/genome.tsv
pixi run --as-is bowtie -f -v 1 -k 1 --best -p 4 --un near/other_miss.fa \
    -x ../03c/index/reference counts/animal.fa near/other.tsv
pixi run --as-is python -B near.py
