#!/usr/bin/env bash
# 02 第 02 步：QC 硬门槛（Adapter Content 与接头残留比例）
set -euo pipefail

root="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/../../.." && pwd)"
source "$root/scripts/project.sh"
cd "$root"
OUT=modules/02_trim_clean/results
mkdir -p modules/02_trim_clean/logs
exec > >(tee modules/02_trim_clean/logs/02_check.log) 2>&1
rm -f -- "$OUT/qc_gate.pass" "$OUT/complete.done"
files="$(mirna_env mirna-core python3 "$root/scripts/project.py" samples --field clean_fastq)"
reads=()
while IFS= read -r file; do reads+=("$file"); done <<< "$files"
gzip -t "${reads[@]}"

mirna_env mirna-qc seqkit stats --all --tabular --threads "$MIRNA_THREADS" \
  "${reads[@]}" > "${OUT}/clean_stats.tsv"

mirna_env mirna-qc multiqc "${OUT}" \
  --outdir "${OUT}/multiqc" --filename multiqc_report.html --force

cat "${OUT}/clean_stats.tsv"

# ---- 改进 H4：QC 硬门槛 ----
# 门槛 1：clean FASTQ 的 FastQC "Adapter Content" 为 FAIL 即不通过。
# 门槛 2：前 200 万条 clean reads 中含接头前 12 nt 的比例 > MIRNA_MAX_ADAPTER_RESIDUAL_PCT（默认 1%）即不通过。
#         explicit 模式用各样本 adapter_3p；small_rna 模式用 Illumina small RNA 接头 TGGAATTCTCGG。
#         v2.2.0：探针由 branches.py probe 按 01b 结论给出（qiaseq_umi 用 QIAseq 接头，cats 用 polyA 后的接头，
#         library_structure 模式用 json 中的接头）；plain + small_rna / explicit 与 v2.1.12 相同。
# 任一样本不通过：写 qc_gate.tsv、非零退出、不生成 qc_gate.pass/complete.done，run_pipeline.sh 不会进入下游。
max_pct="${MIRNA_MAX_ADAPTER_RESIDUAL_PCT:-1}"
probes="$(mirna_env mirna-core python3 "$root/modules/02_trim_clean/lib/branches.py" probe)"
samples="$(cut -f1 <<< "$probes")"
adapters="$(cut -f2 <<< "$probes")"
mapfile -t sample_ids <<< "$samples"
mapfile -t adapter_ids <<< "$adapters"
echo "QC 门槛：Adapter Content != FAIL；接头残留 <= ${max_pct}%（MIRNA_TRIM_MODE=${MIRNA_TRIM_MODE}）"
printf 'sample\tadapter_probe\tfastqc_adapter_content\tresidual_pct\tmax_pct\tstatus\n' > "$OUT/qc_gate.tsv"
failed=0
for i in "${!reads[@]}"; do
    s="${sample_ids[$i]}"; fq="${reads[$i]}"
    probe="${adapter_ids[$i]:0:12}"
    [[ "$probe" =~ ^[ACGTacgt]{8,}$ ]] || { echo "样本 $s 接头不是有效序列（$probe）；请把 UNKNOWN 换成真实接头。" >&2; failed=1; continue; }
    base="$(basename "$fq")"; base="${base%.gz}"; base="${base%.fq}"; base="${base%.fastq}"
    zip="$(ls "$OUT"/"${base}"_fastqc.zip 2>/dev/null | head -n1 || true)"
    ac=NA
    [[ -n "$zip" ]] && ac="$( { unzip -p "$zip" "*/summary.txt" 2>/dev/null || true; } | awk -F'\t' '$2=="Adapter Content"{print $1}')"
    [[ -n "$ac" ]] || ac=NA
    # awk 读满 200 万条后提前 exit，zcat 会收到 SIGPIPE；在 pipefail 下必须吞掉，否则脚本静默退出
    pct="$( { zcat "$fq" 2>/dev/null || true; } | awk -v p="${probe^^}" 'NR%4==2{n++; if(index($0,p)) h++} n>=2000000{exit} END{printf "%.4f", (n? 100*h/n : 0)}')"
    status=PASS
    [[ "$ac" == FAIL ]] && status=FAIL_ADAPTER_CONTENT
    awk -v a="$pct" -v b="$max_pct" 'BEGIN{exit !(a>b)}' && status=FAIL_RESIDUAL
    [[ "$ac" == NA ]] && echo "警告：未找到 $s 的 clean FastQC zip，只用残留比例判定。" >&2
    printf '%s\t%s\t%s\t%s\t%s\t%s\n' "$s" "$probe" "$ac" "$pct" "$max_pct" "$status" >> "$OUT/qc_gate.tsv"
    [[ "$status" == PASS ]] || failed=1
done
cat "$OUT/qc_gate.tsv"
if [[ "$failed" -ne 0 ]]; then
    echo "QC 硬门槛未通过：请核对 01b 结论与真实接头（MIRNA_TRIM_MODE=explicit 或 library_structure）后重跑 02；禁止进入 04。" >&2
    exit 2
fi
touch "$OUT/qc_gate.pass" "$OUT/complete.done"
echo "QC 硬门槛通过：$OUT/qc_gate.pass"
