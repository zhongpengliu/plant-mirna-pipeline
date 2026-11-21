#!/usr/bin/env bash
# 02：用官方 quantifier.pl 比对/计数；保留全部报告命中供 03 去除重复计数。
# 输入：01 的固定前体、双臂和带文库标签的无冗余 reads；输出：官方原始目录和日志。
set -euo pipefail
here="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)"   # 模块目录（本文件在 steps/）
root="$(cd -- "$here/../.." && pwd)"
source "$root/scripts/project.sh"
results="$MIRNA_RUN_ROOT/modules/07_quantification/results"
[[ "$results" != *[[:space:]]* ]] || { echo "quantifier 的路径不能含空白。" >&2; exit 1; }
[[ ! -e "$results/quantifier" ]] || { echo "已有 02 输出，保留现场，不覆盖。" >&2; exit 1; }
mirna_env mirna-core python3 - "$here/lib" "$results" <<'PY'
import sys
from pathlib import Path
sys.path.insert(0, sys.argv[1])
from _common import check_inputs
check_inputs(Path(sys.argv[2]))
PY
mkdir -p "$results/logs" "$results/quantifier"
mirna_env_list mirna-quantification > "$results/logs/environment.txt"
cd "$results/quantifier"
mirna_env mirna-quantification quantifier.pl \
  -p "$results/reference/precursors.fa" -m "$results/reference/mature.fa" \
  -r "$results/all.reads.fa" -g 0 -e 2 -f 5 -T "${MIRNA_THREADS:-12}" -j \
  2>&1 | tee "$results/logs/02_run.log"

# Perl 内部调用失败未必返回非零：还要确认 Bowtie 完整处理了全部无冗余序列。
dirs=(expression_analyses/expression_analyses_*)
[[ ${#dirs[@]} -eq 1 && -f "${dirs[0]}/all.reads.fa_mapped.bwt" ]] || {
  echo "官方比对目录缺失或不唯一；请看 02_run.log。" >&2; exit 1;
}
grep -q '^# reads processed:' "${dirs[0]}/bowtie_reads.out" || {
  echo "Bowtie 未完整结束；不要整理这轮结果。" >&2; exit 1;
}
# 按 read 编号排序，消除多线程输出顺序的影响；空比对文件也允许进入 03。
LC_ALL=C sort -k1,1 -T "$results/quantifier" "${dirs[0]}/all.reads.fa_mapped.bwt" > reads.sorted.bwt
echo "02 完成：官方比对已排序；下一步 03_count_mature.py。"
