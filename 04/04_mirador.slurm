#!/usr/bin/env bash
#SBATCH --job-name=m04_mr
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=64
#SBATCH --mem=160G
#SBATCH --time=06:00:00
#SBATCH --output=logs/mr.%j.log
set -euo pipefail
# 默认全样本，--omit 样本名 单独复算。每次保留独立的配置和逐库预测。
core=(pixi run --as-is -e mirna-core python -B)
out=$("${core[@]}" cohort.py mirador "$@")
"${core[@]}" mirador_input.py "$out"
pixi run --as-is -e mirna-mirador \
    bash -ec 'cd "$1/work"; exec python -B miRador "$1/miRador.ini"' _ "$out"
test -s "$out/run/summary.txt"
test -s "$out/run/finalAnnotatedCandidates.csv"
while read -r sample; do
    test -f "$out/run/libs/${sample}_trimmed_candidate_precursors.txt"
done < "$out/libraries.txt"
cat "$out/run/summary.txt"
