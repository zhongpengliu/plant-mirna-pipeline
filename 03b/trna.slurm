#!/usr/bin/env bash
#SBATCH --job-name=srna_trna
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=12
#SBATCH --mem=36G
#SBATCH --time=12:00:00
#SBATCH --output=logs/trna.%j.log
set -euo pipefail
# 输入为 03a 选定的核基因组。按真核模型扫描，全基因组统一分级。
# 结果保留所有标签。检查 trna_scan/nuclear.log 和 nuclear.out。
test -s ../03a/01_genome/genome.fa
test -s ../03a/01_genome/genome.fa.fai
mkdir trna_scan
cd trna_scan
# 兼容每条染色体只占一行的 FASTA。按原名和原顺序换行，避免反复读取超长行。
cut -f1 ../../03a/01_genome/genome.fa.fai > contigs.txt
pixi run --as-is samtools faidx -n 60 -r contigs.txt \
    ../../03a/01_genome/genome.fa > genome.fa
# -H 和 --detail 分别提供结构打分和分型，两项都供 EukHighConfidenceFilter 使用。
pixi run --as-is tRNAscan-SE -E -H --detail --thread 12 \
    -o scan.out -f scan.ss -a scan.fa -m scan.stats -j scan.gff3 genome.fa
test -s scan.ss
# 某些 Linux 节点无法解析「env perl -w」的脚本首行。由同一 Pixi 环境显式启动。
pixi run --as-is bash -ec 'exec perl -w "$(command -v EukHighConfidenceFilter)" "$@"' _ \
    -i scan.out -s scan.ss -o . -p nuclear
grep -q 'high confidence set' nuclear.out
