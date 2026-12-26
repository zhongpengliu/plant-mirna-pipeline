#!/usr/bin/env bash
#SBATCH --job-name=m09b_targetfinder
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=04:00:00
#SBATCH --output=logs/09b_targetfinder.%j.log
set -euo pipefail
# 输入 09a，查看 09b_targetfinder/targets.raw.tsv 和错误日志。
test -s 09a/summary.tsv
mkdir 09b_targetfinder
cd 09b_targetfinder
ln -s ../09a/mature.fa ../09a/transcripts.fa .
# 仅搜索正向转录本。保留 ssearch36 退出码，防止一部分查询失败却被记录为零命中。
pixi run --as-is -e mirna-targetfinder bash -c '
    set -eu
    export TMPDIR=.
    TARGETFINDER_ALIGNER=$(command -v ssearch36)
    export TARGETFINDER_ALIGNER
    export TARGETFINDER_LOG_DIR="$PWD" TARGETFINDER_FAILURE="$PWD/aligner.failed"
    export PATH="$PWD/../shims:$PATH"
    exec targetfinder_threads.pl -f mature.fa -d transcripts.fa -c 4 \
        -t "$SLURM_CPUS_PER_TASK" -p table -o "$PWD/targets.partial"
' 2> tool.stderr.log
if [[ -f aligner.failed ]] || grep -Eqi 'not found|cannot|error|died|aborted|segmentation|thread .*terminated' tool.stderr.log; then
    echo "TargetFinder 错误，查看 tool.stderr.log 和 aligner.stderr.log" >&2
    exit 1
fi
mv targets.partial targets.raw.tsv
