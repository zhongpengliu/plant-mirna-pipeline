#!/usr/bin/env bash
#SBATCH --job-name=mirna_07
#SBATCH --partition=Low
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=12
#SBATCH --mem=96G
#SBATCH --output=logs/%x.%j.out
#SBATCH --error=logs/%x.%j.err

set -e
ENTRY_DIR="${MIRNA_MODULE_DIR:-${SLURM_SUBMIT_DIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)}}"
source "$ENTRY_DIR/../../scripts/entry_guard.sh" "$ENTRY_DIR" "$@" || exit 2
# 资源与 config/project.env 的 MIRNA_THREADS / MIRNA_MEMORY_GB 保持一致；日志在本模块 logs/（setup.sh 已创建）。
set -eo pipefail
# 07 唯一入口：一个作业内依次跑 steps/ 的各步，参数见 config.sh。
#   sbatch run.slurm        从第一个未完成的步骤接着跑（已完成的跳过）
#   sbatch run.slurm 02     从第 2 步重做（也可写 2 或步骤全名），之后各步一并重做
#   bash run.slurm --list   列出步骤与完成状态；bash run.slurm 也可在本机直接运行
for d in "$(dirname -- "${BASH_SOURCE[0]}")" "${MIRNA_MODULE_DIR:-}" "${SLURM_SUBMIT_DIR:-}"; do
    [[ -f "$d/config.sh" && -f "$d/../../scripts/module.sh" ]] && break
done
source "$d/../../scripts/module.sh" "$d" || { echo "请在模块目录内运行：cd modules/<模块> && sbatch run.slurm" >&2; exit 2; }
if [[ "${1:-}" == --lineage-* ]]; then
 case "$1" in --lineage-preflight) MODE=preflight;; --lineage-impact) MODE=impact;; --lineage-accept) MODE=accept;; *) echo '07诊断只接受preflight/impact/accept'; exit 2;; esac
 [[ $# == 1 ]] || exit 2
 PY="$(python3.8 -c 'import json,sys;print(json.load(open(sys.argv[1]))["tools"]["python"])' "$d/config/lineage_inputs.json")"
 "$PY" -m unittest discover -s "$d/tests" -p test_lineage.py -v
 "$PY" "$d/lib/lineage_impact.py" "$MODE" --root "$MIRNA_RUN_ROOT"
else
 run_module "$@"
fi
