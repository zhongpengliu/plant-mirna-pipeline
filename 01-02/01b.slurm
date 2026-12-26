#!/usr/bin/env bash
#SBATCH --job-name=srna_01b
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=6
#SBATCH --mem=24G
#SBATCH --time=01:00:00
#SBATCH --output=logs/01b.%j.log
set -euo pipefail

# 每次只做指定的一个集合。A 提候选，B 选择切点，C 用独立 reads 验证。
test -s 01a_raw_qc/raw_qc_summary.tsv
case "${1:-}" in
    A) pixi run --as-is -e mirna-qc python -B -u scripts/01b_predict.py ;;
    B|C) pixi run --as-is -e mirna-qc python -B -u scripts/01b_validate.py "$1" ;;
    *) echo "请从 01-02 目录提交 sbatch 01b.slurm A、B 或 C，每次一项"; exit 1 ;;
esac
# 依次查看 01b_prediction/predictions.tsv、01b_decision/decisions.tsv、01b_validation/adapters.tsv。
