#!/usr/bin/env bash
#SBATCH --job-name=srna_rhmm
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=20G
#SBATCH --time=04:00:00
#SBATCH --output=logs/rrna_hmm.%j.log
set -euo pipefail
# 在同一核基因组上用 Barrnap 真核模型复核 rRNA 区域。
# 仅用 GFF3 做位置对照，保留 partial，避免在原始参考旁写入索引。
test -s ../03a/01_genome/genome.fa
mkdir rrna_hmm
pixi run --as-is barrnap --kingdom euk --threads 8 \
    ../03a/01_genome/genome.fa > rrna_hmm/euk.gff3
grep -q $'\trRNA\t' rrna_hmm/euk.gff3
