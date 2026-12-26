#!/usr/bin/env bash
#SBATCH --job-name=rfam_index
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=03:00:00
#SBATCH --output=logs/rfam_index.%j.log
set -euo pipefail
# 可选。03b 的 rfam.slurm 完成后单独运行。供 miRDeep-P2 使用，不替换 03c 的注释索引。
mkdir rfam_index
gzip -dc ../03b/rfam/rfam.fa.gz > rfam_index/reference.fa
pixi run --as-is -e mirna-mirdp2 bowtie-build --threads 4 rfam_index/reference.fa rfam_index/rfam_index
for part in 1 2 3 4 rev.1 rev.2; do
    test -s "rfam_index/rfam_index.$part.ebwt"
done
echo "检查 resources.toml 中 rfam_index 前缀为 rfam_index/rfam_index"
