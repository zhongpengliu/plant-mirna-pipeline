#!/usr/bin/env bash
#SBATCH --job-name=srna_map
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=20
#SBATCH --mem=40G
#SBATCH --time=12:00:00
#SBATCH --output=logs/map.%j.log
set -euo pipefail
# 分开提交 sbatch 03_map.slurm genome 和 sbatch 03_map.slurm ncrna。
# 两次都读完整序列集，正反向全长精确匹配，不限制位置数。
case "$1" in
    genome) prefix=../03a/01_genome/genome ;;
    ncrna)  prefix=index/reference ;;
    *) echo "参数应为 genome 或 ncrna" >&2; exit 1 ;;
esac
mkdir "$1"
# 原始位置四列为数字 ID、方向、参考名、从 0 起算的左端。保留所有命中供复查。
pixi run --as-is bowtie -f -v 0 -a -p 16 --suppress 5,6,7,8 \
    -x "$prefix" counts/reads.fa 2> "$1/bowtie.log" |
    pixi run --as-is pigz -p 4 -1 > "$1/hits.tsv.gz"
cat "$1/bowtie.log"
