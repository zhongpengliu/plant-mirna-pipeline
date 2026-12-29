#!/usr/bin/env bash
#SBATCH --job-name=m06_arm_order
#SBATCH --cpus-per-task=12
#SBATCH --mem=32G
#SBATCH --time=04:00:00
#SBATCH --output=logs/order.%j.log
set -euo pipefail
# 在 06/ 提交。专项对照只改变先提交的臂。旧版用无后缀和 .star 指定先后顺序。
# 本次对照不进入主分析、不挑选更好的一次分数。
mkdir optional/order
pixi run --as-is python -B - <<'PY'
from pathlib import Path
from tables import fasta, table
from prepare import scoring_copy
scoring_copy(Path("optional/order"))
inputs = Path("06a/inputs")
arms = fasta(inputs/"mature.fa")
with Path("optional/order/reverse.fa").open("x") as out:
    for row in table(inputs/"id_map.tsv"):
        k = row["mirscore_id"]
        out.write(">"+k+"\n"+arms[k+"-3p"]+"\n>"+k+".star\n"+arms[k+"-5p"]+"\n")
PY
cd optional/order
ln -s ../../06a/inputs inputs
GS_OPTIONS="-dDEVICEWIDTHPOINTS=792 -dDEVICEHEIGHTPOINTS=792 -dFIXEDMEDIA" \
pixi run --as-is python -B miRScore_scoring.py \
  -hairpin inputs/hairpin.fa -mature reverse.fa -fastq inputs/A*_trimmed.fq \
  -kingdom plant -threads 12 -out "$PWD/mirscore" 2>&1 | tee score.log
grep -q 'Run Completed!' score.log
test -s mirscore/miRScore_results.csv
test -s mirscore/reads.csv
test -s mirscore/alignments/merged.bam
cd ../..
pixi run --as-is python -B plot_arms.py optional/order
pixi run --as-is python -B check_plots.py optional/order --report optional/order/structure_check.tsv
echo "顺序对照结束，保留原始分数。查看 optional/order/structure_check.tsv。"
