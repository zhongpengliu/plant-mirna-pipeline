#!/usr/bin/env bash
# 安装前预检（bash setup.sh --check）：工程配置、样本表、环境后端与磁盘空间（只读，不安装）
set -euo pipefail

script_dir="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
run_root="$(cd -- "${script_dir}/.." && pwd)"
config_file="${run_root}/config/project.env"
sample_file="${run_root}/config/samples.tsv"
log_file="${run_root}/logs/setup/preflight.log"
state_file="${run_root}/state/preflight.tsv"

mkdir -p "$(dirname -- "${log_file}")" "${run_root}/state"
exec > >(tee "${log_file}") 2>&1

if [[ ! -f "${config_file}" ]]; then
  echo "ERROR: missing ${config_file}"
  echo "Run: cp config/project.env.template config/project.env"
  exit 1
fi

# shellcheck disable=SC1090
source "${run_root}/scripts/project.sh"

printf 'check\tstatus\tdetail\n' > "${state_file}"
failed=0

record() {
  local check_name="$1"
  local check_status="$2"
  local detail="$3"
  printf '%s\t%s\t%s\n' "${check_name}" "${check_status}" "${detail}" | tee -a "${state_file}"
  if [[ "${check_status}" == "FAIL" ]]; then
    failed=1
  fi
}

if [[ "$(uname -s)" == "Linux" ]]; then
  record "operating_system" "PASS" "$(uname -srmo)"
else
  record "operating_system" "FAIL" "miRNA production environments must be created on the Linux server; detected $(uname -s)"
fi

case "$(uname -m)" in
  x86_64|amd64) record "architecture" "PASS" "$(uname -m)" ;;
  *) record "architecture" "WARN" "$(uname -m); verify Bioconda package availability" ;;
esac

backend="${MIRNA_ENV_BACKEND:-pixi}"
case "$backend" in
  pixi)
    read -r _ws _manifest pixi_bin _root < <(_mirna_pixi_paths)
    if [[ -x "$pixi_bin" ]] && mirna_env mirna-core true 2>/dev/null; then
      record "env_backend" "PASS" "pixi: $pixi_bin；环境 $_ws/.pixi/envs"
    else
      record "env_backend" "FAIL" "工作流内 pixi 或环境未就绪；请在登录节点运行 bash $_ws/setup.sh"
    fi ;;
  micromamba)
    if command -v micromamba >/dev/null 2>&1; then record "env_backend" "PASS" "micromamba: $(command -v micromamba)"
    else record "env_backend" "FAIL" "MIRNA_ENV_BACKEND=micromamba 但找不到 micromamba"; fi ;;
  *) record "env_backend" "FAIL" "MIRNA_ENV_BACKEND=${backend}：可选 pixi|micromamba" ;;
esac

for required_command in awk sort gzip md5sum df; do
  if command -v "${required_command}" >/dev/null 2>&1; then
    record "command_${required_command}" "PASS" "$(command -v "${required_command}")"
  else
    record "command_${required_command}" "FAIL" "not found in PATH"
  fi
done

if [[ -z "${MIRNA_RAW_DIR:-}" ]]; then
  record "rawdata_directory" "SKIP" "由样本表逐个指定 FASTQ 绝对路径"
elif [[ -d "${MIRNA_RAW_DIR}" ]]; then
  record "rawdata_directory" "PASS" "${MIRNA_RAW_DIR}"
else
  record "rawdata_directory" "FAIL" "${MIRNA_RAW_DIR}"
fi

for input_spec in \
  "genome_fasta:${MIRNA_GENOME_FASTA:-}" \
  "gene_gff3:${MIRNA_GENE_GFF3:-}" \
  "te_gff:${MIRNA_TE_GFF:-}" \
  "md5_manifest:${MIRNA_MD5_FILE:-}"; do
  input_name="${input_spec%%:*}"
  input_path="${input_spec#*:}"
  if [[ -z "$input_path" && ( "$input_name" == te_gff || "$input_name" == md5_manifest ) ]]; then
    record "$input_name" "SKIP" "未提供可选文件；需要它的步骤另行说明"
  elif [[ "$input_path" = /* && -s "${input_path}" ]]; then
    record "${input_name}" "PASS" "${input_path}"
  else
    record "${input_name}" "FAIL" "missing or empty: ${input_path}"
  fi
done

if [[ ! -s "${sample_file}" ]]; then
  record "samples_table" "FAIL" "missing or empty: ${sample_file}"
else
  if samples="$(mirna_env mirna-core python3 "$run_root/scripts/project.py" samples --require-fastq)"; then
    sample_count="$(printf '%s\n' "$samples" | awk 'NR>1 {n++} END {print n+0}')"
    record "samples_table" "PASS" "$sample_count 个独立样本；路径、编号和重复标记已核对"
    while IFS=$'\t' read -r sample group replicate fastq clean code; do
      [[ "$sample" == sample && "$code" == code ]] && continue
      record "fastq_${sample}" "PASS" "$fastq"
    done <<< "$samples"
  else
    record "samples_table" "FAIL" "请按上方错误检查当前工程配置和样本表"
  fi
fi

# 06b / 09 的已知 miRNA 参考库（config.yaml homology.databases）；只在 06b 才需要，缺失记 WARN
if refs_detail="$(mirna_env mirna-core python3 "$run_root/scripts/mirna_reference.py" check 2>&1)"; then
  record "known_mirna_references" "PASS" "$(printf '%s\n' "$refs_detail" | awk -F'\t' '$1 ~ /_(version|records_used)$/ {printf "%s=%s ", $1, $2}')"
else
  record "known_mirna_references" "WARN" "$(printf '%s' "$refs_detail" | tail -n 1)"
fi

available_kb="$(df -Pk "${run_root}" | awk 'NR==2 {print $4}')"
record "workspace_free_space_kb" "PASS" "${available_kb}"
record "configured_resources" "PASS" "threads=${MIRNA_THREADS}; memory_gb=${MIRNA_MEMORY_GB}"

if [[ "${failed}" -ne 0 ]]; then
  echo "PRECHECK FAILED. Fix all FAIL rows in ${state_file}."
  exit 1
fi

echo "工程输入检查通过；现有软件环境继续复用，无需重新安装。"
