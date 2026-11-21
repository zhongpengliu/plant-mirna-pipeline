#!/usr/bin/env bash
set -euo pipefail

here="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
source "$here/../lib/discovery.sh"
# miRador 在工作副本内查找 genome/bowtieIndex/genome.*。先检查 03，再准备 reads。
reference="$root/modules/03_reference/results"
index="$reference/indexes/genome"
index_dir="$here/work/miRador/genome/bowtieIndex"
[[ ! -e "$here/work/miRador" && ! -L "$here/work/miRador" ]] || {
    echo "miRador 工作副本已存在，请先保留旧副本或使用独立运行目录：$here/work/miRador" >&2
    exit 1
}
suffix="$(reference_bowtie_index_suffix)"
summary="$(mirna_env mirna-mirador bowtie-inspect --summary "$index")"
if ! diff -u <(cut -f1,2 "$reference/genome.fa.fai") \
    <(awk -F '\t' '/^Sequence-[0-9]+\t/ {print $2 "\t" $3}' <<< "$summary"); then
    echo "miRador 环境读取的索引与模块 03 的染色体名称、长度或顺序不一致。" >&2
    exit 1
fi

"${discovery_python[@]}" "$root/modules/04_discovery/lib/discovery.py" prepare-mirador --root "$root" \
  --shared "$MIRNA_SHARED_ROOT" --genome "$MIRNA_GENOME_FASTA" \
  --organism "${MIRNA_ORGANISM:-}" --threads "$MIRNA_THREADS" \
  --einverted-jobs "${MIRADOR_EINVERTED_JOBS:-}" --annotation-jobs "${MIRADOR_ANNOTATION_JOBS:-}"
mkdir -p "$index_dir"
for part in 1 2 3 4 rev.1 rev.2; do
    ln -s -- "$index.$part.$suffix" "$index_dir/genome.$part.$suffix"
done
echo "miRador 复用模块 03 的 Bowtie 索引：$index.*.$suffix"
echo "miRador 输入与项目工作副本已准备；运行配置：$here/inputs/miRador.ini"
