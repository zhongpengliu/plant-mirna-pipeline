#!/usr/bin/env bash
#SBATCH --job-name=m06_score
#SBATCH --cpus-per-task=12
#SBATCH --mem=32G
#SBATCH --time=04:00:00
#SBATCH --output=logs/06a.%j.log
set -euo pipefail
# 从 06/ 运行。只对 05c 窗口作官方植物评分，各生物学文库单独输入。
pixi run --as-is python -B prepare.py
cd 06a
# 仅本次绘图使用宽页面。评分副本保留官方算法和 strucVis，双臂图等最终 CSV 写完再生成。
GS_OPTIONS="-dDEVICEWIDTHPOINTS=792 -dDEVICEHEIGHTPOINTS=792 -dFIXEDMEDIA" \
pixi run --as-is python -B miRScore_scoring.py \
  -hairpin inputs/hairpin.fa -mature inputs/mature.fa -fastq inputs/A*_trimmed.fq \
  -kingdom plant -threads 12 -out "$PWD/mirscore" 2>&1 | tee score.log

# 工具部分异常会返回 0，须同时确认结束标记和结果文件。
grep -q 'Run Completed!' score.log
test -s mirscore/miRScore_results.csv
test -s mirscore/reads.csv
test -s mirscore/alignments/merged.bam
cd ..
pixi run --as-is python -B plot_arms.py 06a
pixi run --as-is python -B check_plots.py 06a --report 06a/structure_check.tsv
echo "06a 完成。查看评分表、逐库表和 06a/structure_check.tsv。"
