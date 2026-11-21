#!/usr/bin/env bash
# 目的：为清单内每个文库独立准备 clean FASTQ；不依赖 miRador 分支。
# 输出：本模块 inputs/fastq_list.txt，每行一个 FASTQ 的绝对路径。
set -euo pipefail

here="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
source "$here/../lib/discovery.sh"
require_discovery_genome
"${discovery_python[@]}" "$root/modules/04_discovery/lib/discovery.py" prepare-reads --root "$root" \
  --branch mirdp2 --genome "$MIRNA_GENOME_FASTA"
echo "文库清单已准备：$here/inputs/libraries.tsv 和 fastq_list.txt"
