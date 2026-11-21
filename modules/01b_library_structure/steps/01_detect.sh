#!/usr/bin/env bash
# 01b 建库结构自动检测（v2.2.0）。只读原始 FASTQ，输出 library_structure.json。
# 输出目录：$MIRNA_OUTDIR/01b_library_structure（未设 MIRNA_OUTDIR 时为 modules/01b_library_structure/results）。
# 可重复运行：每次覆盖本模块输出；判定失败时删除旧 json，避免 02 读到过期结论。
set -euo pipefail

root="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/../../.." && pwd)"
source "$root/scripts/project.sh"
cd "$root"
OUT="$(mirna_env mirna-core python3 "$root/scripts/project.py" outdir 01b_library_structure)"
mkdir -p "$OUT/logs"
if [[ -z "${MIRNA_OUTDIR:-}" ]]; then
    echo "警告：未设置 MIRNA_OUTDIR，01b 结果写入代码树 $OUT；正式运行请在 project.env 设 MIRNA_OUTDIR=.../runs/<日期>_v2.2.0。" >&2
fi
exec > >(tee "$OUT/logs/run.log") 2>&1
echo "01b 输出目录：$OUT"
mirna_env mirna-core python3 "$root/modules/01b_library_structure/lib/detect.py" --outdir "$OUT"
