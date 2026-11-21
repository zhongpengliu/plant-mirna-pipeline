#!/usr/bin/env bash
# Run the registered engine; analysis never edits its environment or reference.
set -euo pipefail
here="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
source "$here/../lib/discovery.sh"
require_discovery_genome
load_discovery_samples
OUT=modules/04_discovery/mirdp2
INDEX="$root/modules/03_reference/results/indexes/genome"
suffix="$(check_bowtie_index "$INDEX")"
TOOL=$(mirna_env mirna-mirdp2 bash -c 'command -v miRDP2-v1.1.4_pipeline.bash')
TOOL=$("${discovery_python[@]}" -c 'from pathlib import Path; import sys; print(Path(sys.argv[1]).resolve())' "$TOOL")
RFAM="$MIRNA_SHARED_ROOT/references/rfam/15.1/rfam_index"
if ! rfam_suffix="$(check_bowtie_index "$RFAM")"; then
  echo "公共 Rfam 参考未准备完整；请从工程根目录完成正式安装：bash setup.sh --existing" >&2
  exit 1
fi
if grep -Fq 'seq="$results_folder/${filename}.ori.fa"' "$TOOL"; then
  echo "P2 入口尚未准备完整；请从工程根目录完成正式安装：bash setup.sh --existing" >&2; exit 1
fi
for part in 1 2 3 4 rev.1 rev.2; do
  "${discovery_python[@]}" -c 'from pathlib import Path; import sys; a,b=map(Path,sys.argv[1:]); sys.exit(0 if a.is_file() and a.resolve()==b.resolve() else 1)' \
    "$(dirname "$TOOL")/scripts/index/rfam_index.$part.$rfam_suffix" "$RFAM.$part.$rfam_suffix" || {
    echo "P2 尚未连接公共 Rfam 15.1；请从工程根目录完成正式安装：bash setup.sh --existing" >&2; exit 1;
  }
done
test -s "$OUT/inputs/fastq_list.txt" || { echo "请先运行 01_prepare.sh" >&2; exit 1; }
for path in "$OUT/results/run" "$OUT/work"; do
  [[ ! -e "$path" && ! -L "$path" ]] || { echo "输出已存在：$path；请使用独立目录" >&2; exit 1; }
done
mkdir -p "$OUT/logs"
# Start the P2 environment once; library processes inherit its Bowtie, Perl and RNAfold.
python_path=$("${discovery_python[@]}" -c 'import sys; print(sys.executable)')
mirna_env mirna-mirdp2 "$python_path" -B "$here/run_libraries.py" --engine "$TOOL" \
  --genome "$MIRNA_GENOME_FASTA" --index "$INDEX" --index-format "$suffix" --threads "$MIRNA_THREADS" \
  2>&1 | tee -a "$OUT/logs/03_run.log"
