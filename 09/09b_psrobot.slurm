#!/usr/bin/env bash
#SBATCH --job-name=m09b_psrobot
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=04:00:00
#SBATCH --output=logs/09b_psrobot.%j.log
set -euo pipefail
# 输入 09a，查看 09b_psrobot/tool.log 和 targets.raw.gTP。旧 C 程序只传短文件名。
test -s 09a/summary.tsv
mkdir 09b_psrobot
cd 09b_psrobot
ln -s ../09a/mature.fa ../09a/transcripts.fa .
pixi run --as-is -e mirna-psrobot ../psrobot/psRobot_tar \
    -s mature.fa -t transcripts.fa -ts 2.5 -p "$SLURM_CPUS_PER_TASK" -o targets.partial > tool.log 2>&1
# 作者的部分内部错误返回 0，必须保留日志检查。
if grep -Eqi 'cannot|error|failed|aborted|segmentation|not found' tool.log; then
    echo "psRobot 错误，查看 tool.log" >&2
    exit 1
fi
mv targets.partial targets.raw.gTP
