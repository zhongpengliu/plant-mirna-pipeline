#!/usr/bin/env bash
# 01a 第 01 步：FastQC + seqkit stats + MultiQC（只处理样本表登记的 FASTQ）
set -euo pipefail

root="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/../../.." && pwd)"
source "$root/scripts/project.sh"
cd "$root"
OUT=modules/01a_raw_qc/results
mkdir -p "${OUT}"/{fastqc,multiqc} modules/01a_raw_qc/{logs,inputs}
exec > >(tee modules/01a_raw_qc/logs/run.log) 2>&1

# 只处理样本表登记的文件；内部以样本名命名，避免不同目录的同名 FASTQ 相互覆盖。
samples="$(mirna_env mirna-core python3 "$root/scripts/project.py" samples --require-fastq)"
reads=()
while IFS=$'\t' read -r sample group replicate fastq clean code; do
    [[ "$sample" == sample && "$code" == code ]] && continue
    link="$root/modules/01a_raw_qc/inputs/${sample}.fq.gz"
    if [[ -e "$link" || -L "$link" ]]; then
        [[ "$(readlink "$link")" == "$fastq" ]] || { echo "已有输入与样本表不一致：$link" >&2; exit 1; }
    else
        ln -s "$fastq" "$link"
    fi
    reads+=("$link")
done <<< "$samples"
if [[ -n "${MIRNA_MD5_FILE:-}" ]]; then
    [[ "$MIRNA_MD5_FILE" = /* ]] || { echo "MD5 清单必须是绝对路径。" >&2; exit 1; }
    (cd "$(dirname "$MIRNA_MD5_FILE")" && md5sum -c "$MIRNA_MD5_FILE")
else
    echo "未提供 MD5 清单：不做传输校验，仍检查各 FASTQ 的 gzip 完整性。"
fi
gzip -t "${reads[@]}"

mirna_env mirna-qc fastqc \
  --threads "${MIRNA_THREADS}" --outdir "${OUT}/fastqc" "${reads[@]}"

mirna_env mirna-qc seqkit stats --all --tabular \
  --threads "${MIRNA_THREADS}" "${reads[@]}" > "${OUT}/seqkit_stats.tsv"

mirna_env mirna-qc multiqc "${OUT}/fastqc" \
  --outdir "${OUT}/multiqc" --filename multiqc_report.html --force
