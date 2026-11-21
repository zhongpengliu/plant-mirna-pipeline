#!/usr/bin/env bash
set -euo pipefail

here="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
source "$here/../lib/discovery.sh"
OUT=modules/04_discovery/mirador
test -f "$OUT/work/miRador/miRador/__main__.py" || { echo "请先运行01_prepare.sh" >&2; exit 1; }
test -f "$OUT/inputs/genome.fa" || { echo "请先运行01_prepare.sh" >&2; exit 1; }
test ! -e "$OUT/results/run" || { echo "结果目录已存在，停止以避免覆盖" >&2; exit 1; }
suffix="$(reference_bowtie_index_suffix)"
[[ "$OUT/inputs/genome.fa" -ef "$MIRNA_GENOME_FASTA" ]] || {
    echo "miRador 准备时的基因组与当前配置不符，请重新准备输入。" >&2
    exit 1
}
index="$root/modules/03_reference/results/indexes/genome"
local_index="$here/work/miRador/genome/bowtieIndex/genome"
for part in 1 2 3 4 rev.1 rev.2; do
    [[ -L "$local_index.$part.$suffix" && "$local_index.$part.$suffix" -ef "$index.$part.$suffix" ]] || {
        echo "miRador 工作副本的 Bowtie 索引链接不完整或与模块 03 不符，请重新准备输入。" >&2
        exit 1
    }
done
"${discovery_python[@]}" "$root/modules/04_discovery/lib/discovery.py" validate-libraries --root "$root" \
  --branch mirador --threads "$MIRNA_THREADS"

cd "$root/$OUT/work/miRador"
mirna_env mirna-mirador python3 miRador \
  "$root/$OUT/inputs/miRador.ini" \
  2>&1 | tee "$root/$OUT/logs/02_run.log"
