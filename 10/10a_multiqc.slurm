#!/usr/bin/env bash
#SBATCH --job-name=m10aq
#SBATCH --cpus-per-task=2
#SBATCH --mem=6G
#SBATCH --time=00:30:00
#SBATCH --output=logs/10aq.%j.log
set -euo pipefail
# 各文库的 10a 完成后单独提交。查看原始与清洗后质控汇总。
mkdir 10a_qc
pixi run --as-is -e qc multiqc --fullnames 10a -o 10a_qc --require-logs -m fastqc -m fastp
# 每库必须有原始和清洗后两份 FastQC，以免默认同名折叠。
pixi run --as-is -e qc python -B - <<'PY'
from pare_io import rows, libraries
from pathlib import Path
libs = libraries()
names = {Path(x["fastq"]).name for x in libs.values()} | {s + ".clean.fq.gz" for s in libs}
seen = [r["Filename"] for r in rows("10a_qc/multiqc_data/multiqc_fastqc.txt")]
if set(seen) != names or len(seen) != 2*len(libs):
    raise ValueError("MultiQC 的原始与清洗后名称冲突，请核查")
PY
