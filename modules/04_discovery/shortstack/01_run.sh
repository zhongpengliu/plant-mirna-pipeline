#!/usr/bin/env bash
# 输入：clean FASTQ 和模块 03 的参考索引；输出：results/run/ 的位点、计数与候选。
set -euo pipefail

here="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)"
source "$here/../lib/discovery.sh"
require_discovery_genome
load_discovery_samples
OUT=modules/04_discovery/shortstack
reference="$root/modules/03_reference/results"
suffix="$(reference_bowtie_index_suffix)"
prepare_jobs=$("${discovery_python[@]}" "$discovery_dir/discovery.py" shortstack-prepare-jobs \
  --root "$root" --threads "$MIRNA_THREADS")
mkdir -p "$OUT/results" "$OUT/logs"
[[ ! -e "$OUT/results/run" && ! -L "$OUT/results/run" ]] || { echo "结果目录已存在：$OUT/results/run" >&2; exit 1; }

reads=("${clean_reads[@]}")
for f in "${reads[@]}"; do test -s "$f" || { echo "缺少 clean FASTQ：$f" >&2; exit 1; }; done

"${discovery_python[@]}" - "$root" "$MIRNA_GENOME_FASTA" "$reference" "$PWD/$OUT/results" "$suffix" <<'PY'
import sys
from pathlib import Path

root, genome, reference, output = map(Path, sys.argv[1:5])
suffix = sys.argv[5]
sys.path.insert(0, str(root / "modules/04_discovery/lib"))
from discovery import reference_link

try:
    other_suffix = "ebwt" if suffix == "ebwtl" else "ebwtl"
    if list(output.glob(f"genome.fa.*.{other_suffix}")):
        raise ValueError("ShortStack 目录已有另一种 Bowtie 索引，请使用独立目录")
    reference_link(genome, output / "genome.fa", root)
    reference_link(reference / "genome.fa.fai", output / "genome.fa.fai", root)
    for part in ("1", "2", "3", "4", "rev.1", "rev.2"):
        reference_link(reference / f"indexes/genome.{part}.{suffix}",
                       output / f"genome.fa.{part}.{suffix}", root)
except (OSError, ValueError) as error:
    raise SystemExit(error)
PY
echo "ShortStack 复用模块 03 的 Bowtie 索引（$suffix）。"

if (( prepare_jobs > 1 && ${#reads[@]} > 1 )); then
  # 计数后的 FASTA 按样本表顺序返回，全部交给同一次 ShortStack 分析。
  prepared=$(mirna_env mirna-shortstack python -B "$here/prepare_libraries.py" \
    "$PWD/$OUT/results/condensed" "$prepare_jobs" "$MIRNA_THREADS" "$MIRNA_MEMORY_GB" "${reads[@]}")
  mapfile -t reads <<< "$prepared"
fi

mirna_env mirna-shortstack ShortStack \
  --genomefile "$PWD/$OUT/results/genome.fa" \
  --readfile "${reads[@]}" \
  --threads "$MIRNA_THREADS" --dn_mirna \
  --outdir "$PWD/$OUT/results/run" \
  2>&1 | tee "$OUT/logs/01_run.log"
