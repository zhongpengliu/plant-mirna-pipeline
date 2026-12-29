#!/usr/bin/env bash
#SBATCH --job-name=srna_index
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=04:00:00
#SBATCH --output=logs/index.%j.log
set -euo pipefail
# 只为 03b 的其他 RNA 建索引。miRNA 成熟体和星形链后面按两端完全相同核对。
plastid=$(pixi run --as-is python -B -c 'from evidence import plastid_accession; print(plastid_accession() or "")')
mkdir index
pixi run --as-is pigz -dc ../03b/rfam/rfam.fa.gz > index/reference.fa
cat ../03b/tRNA/species_tRNA.fa ../03b/rRNA/species_rRNA.fa >> index/reference.fa
if [[ -n "$plastid" ]]; then
    cat ../03b/plastid/plastid_tRNA.fa ../03b/plastid/plastid_rRNA.fa \
        ../03b/plastid/plastid.fa >> index/reference.fa
fi
# 保留 FASTA 标题。offrate 只影响索引大小与多重比对速度。完成后看日志和六个索引文件。
pixi run --as-is bowtie-build --threads 8 --offrate 3 index/reference.fa index/reference
