#!/usr/bin/env bash
# 核验环境并冻结版本（不安装、不联网，登录节点或计算节点均可运行）。
# 不带参数：核验全部环境；带一个环境名：只核验和冻结该环境。
# 单环境模式不覆盖旧的全环境版本表，也不要求其他软件的源码目录。
set -euo pipefail

script_dir="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
run_root="$(cd -- "${script_dir}/.." && pwd)"
MIRNA_CONFIG_OPTIONAL=1 source "$run_root/scripts/project.sh"
state_dir="${run_root}/state"
log_file="${run_root}/logs/setup/verify_envs.log"
version_file="${state_dir}/environment_versions.tsv"
source "$script_dir/env.sh"
mapfile -t env_names < <(all_env_names)
if [[ "$#" -gt 1 ]]; then
  echo "用法：bash scripts/verify_envs.sh [一个环境名]" >&2
  exit 1
elif [[ "$#" -eq 1 ]]; then
  [[ " ${env_names[*]} " == *" $1 "* ]] || { echo "未知环境：$1" >&2; exit 1; }
  env_names=("$1")
  version_file="${state_dir}/${1}.versions.tsv"
  log_file="${run_root}/logs/setup/verify_envs.${1}.log"
fi

mkdir -p "${state_dir}" "$(dirname -- "${log_file}")"
exec > >(tee "${log_file}") 2>&1

verify() {
  local env_name="$1"
  local description="$2"
  local command_text="$3"
  local path_guard
  echo "VERIFY: ${env_name} :: ${description}"
  path_guard='
    set -euo pipefail
    if [[ -z "${CONDA_PREFIX:-}" ]]; then
      echo "ERROR: CONDA_PREFIX is not set inside the selected environment." >&2
      exit 1
    fi
    case ":${PATH}:" in
      *":${CONDA_PREFIX}/bin:"*) ;;
      *)
        echo "ERROR: ${CONDA_PREFIX}/bin is missing from PATH." >&2
        exit 1
        ;;
    esac
    echo "CONDA_PREFIX=${CONDA_PREFIX}"
    # 含 BLAST 的环境（mirador、mirdp2、srnaminer、targets）：真正运行 blastn，并拒绝依赖宿主机 libnsl.so.1 的旧版二进制
    # （admin1 上 blast 2.5.0 因缺 libnsl.so.1 无法启动；本机有该系统库时 -version 也能过，故另查 ldd）。
    if command -v blastn >/dev/null; then
      blastn -version | head -n 1
      if ldd "$(command -v blastn)" | grep -q "libnsl\.so\.1"; then
        echo "ERROR: blastn 依赖宿主机 libnsl.so.1，换服务器即无法启动；请把 envs/*.yml 中的 blast 钉到新版本。" >&2; exit 1
      fi
    fi
  '
  mirna_env "${env_name}" bash -c "${path_guard}"$'\n'"${command_text}"
}

for env_name in "${env_names[@]}"; do
  case "$env_name" in
    mirna-core)
      verify "$env_name" "core commands" \
        'python --version && samtools --version | head -n 1 && bedtools --version && gffread --version' ;;
    mirna-qc)
      verify "$env_name" "QC commands" \
        'fastqc --version && fastp --version && multiqc --version && cutadapt --version && trim_galore --version && seqkit version && umi_tools --version && mirtrace --version' ;;
    mirna-shortstack)
      verify "$env_name" "ShortStack" 'command -v ShortStack && ShortStack --version' ;;
    mirna-mirador)
      [[ -f "$MIRNA_SHARED_ROOT/sources/miRador/miRador/__main__.py" ]] || { echo "ERROR: shared miRador source checkout is missing." >&2; exit 1; }
      (cd "$MIRNA_SHARED_ROOT/sources/miRador" && sha256sum -c "$MIRNA_SHARED_ROOT/metadata/miRador.source.sha256")
      verify "$env_name" "miRador dependencies" \
        'python3 -c "import Bio, PyPDF2; print(Bio.__version__, PyPDF2.__version__)" && bowtie --version | head -n 1 && RNAfold --version | head -n 1 && einverted -help >/dev/null 2>&1' ;;
    mirna-mirdp2)
      [[ -f "$MIRNA_SHARED_ROOT/sources/miRDeep-P2_pipeline/script/parse_miRDP2_prediction.pl" ]] || { echo "ERROR: shared miRDeep-P2_pipeline helper checkout is missing." >&2; exit 1; }
      (cd "$MIRNA_SHARED_ROOT/sources/miRDeep-P2_pipeline" && sha256sum -c "$MIRNA_SHARED_ROOT/metadata/miRDeep-P2_pipeline.source.sha256")
      verify "$env_name" "miRDeep-P2 dependencies" \
        'command -v miRDP2-v1.1.4_pipeline.bash && perl -v | head -n 2 && bowtie --version | head -n 1 && RNAfold --version | head -n 1'
      (cd "$MIRNA_SHARED_ROOT" && sha256sum -c metadata/rfam15_1_index.sha256) ;;
    mirna-srnaminer)
      # 帮助检查入口，导入检查 Python 依赖；这些检查不运行数据预测。
      verify "$env_name" "sRNAminer and dependencies" '
        sRNAminer -h
        sRNAminer miRNA_identification -h
        sRNAminer sRNA_target -h
        python -c "import numpy, pandas, Bio; from miRNA_part import miRNA_identification; print(\"sRNAminer Python dependencies OK\")"
        java -version
        bowtie --version | head -n 1
        samtools --version | head -n 1
        RNAfold --version
        blastn -version
        parallel --version | head -n 1
        command -v fasta36' ;;
    mirna-mirscore)
      verify "$env_name" "miRScore and PDF utilities" '
        miRScore -help
        python -c "import Bio, pandas, pysam, tqdm; print(\"miRScore Python dependencies OK\")"
        bowtie --version | head -n 1
        samtools --version | head -n 1
        RNAfold --version
        cutadapt --version
        gs --version
        command -v RNAplot
        command -v strucVis
        command -v ps2pdf' ;;
    mirna-quantification)
      # quantifier 没有常规 --version；保存源码哈希、检查所用参数与 Perl 启动。
      verify "$env_name" "miRDeep2 quantifier and Bowtie" '
        command -v quantifier.pl
        command -v mapper.pl
        perl -c "$(command -v quantifier.pl)"
        { quantifier.pl -u 2>&1 || true; } | grep -q "Allowed species arguments"   # 上游 -u 打印物种后以 die 退出（非 0）
        grep -q "T:PWU" "$(command -v quantifier.pl)"
        sha256sum "$(command -v quantifier.pl)"
        bowtie --version | head -n 1
        bowtie-build --version | head -n 1' ;;
    mirna-rstats)
      verify "$env_name" "R and DESeq2" \
        'Rscript -e "suppressMessages({library(DESeq2); library(GO.db); library(GenomeInfoDbData)}); cat(R.version.string, \"\\t\", as.character(packageVersion(\"DESeq2\")), \"\\n\")"' ;;
    mirna-targets)
      verify "$env_name" "target utilities" \
        'python --version && perl -v | head -n 2 && blastn -version | head -n 1 && bedtools --version' ;;
    mirna-targetfinder)
      verify "$env_name" "TargetFinder entry points (no prediction)" '
        command -v targetfinder.pl
        command -v targetfinder_threads.pl
        command -v ssearch36
        perl -Mthreads -MThread::Queue -e "print qq(Perl threads OK\\n)"
        perl -c "$(command -v targetfinder.pl)"
        perl -c "$(command -v targetfinder_threads.pl)"' ;;
    mirna-psrobot)
      verify "$env_name" "psRobot_tar bounds-v1 entry point (no prediction)" \
        'command -v psRobot_tar_bounds_v1 && psRobot_tar_bounds_v1 -h && sha256sum "$(command -v psRobot_tar_bounds_v1)"' ;;
    mirna-mirnatarget)
      verify "$env_name" "MiRNATarget pinned source and entry points (no prediction)" '
        python "$MIRNA_RUN_ROOT/modules/09_target_prediction/lib/install/mirnatarget_source.py" verify \
          --shared "$MIRNA_SHARED_ROOT" --prefix "$CONDA_PREFIX" \
          --patch "$MIRNA_RUN_ROOT/modules/09_target_prediction/lib/install/patches/mirnatarget_runtime.patch"
        python --version
        command -v ssearch36
        mirnatarget-parse-ssearch --help
        mirnatarget-score --help' ;;
    mirna-degradome)
      verify "$env_name" "PAREsnip2 installed bundle, Java and plotting" '
        python "$MIRNA_RUN_ROOT/modules/10_degradome/lib/paresnip2_install.py" verify \
          --shared "$MIRNA_SHARED_ROOT" --prefix "$CONDA_PREFIX"
        java -version
        RNAplex --version
        bowtie --version | head -n 1
        python -c "import matplotlib; print(matplotlib.__version__)"
        command -v paresnip2' ;;
    mirna-tapir)
      verify "$env_name" "TAPIR-hybrid entry points (no prediction)" '
        command -v tapir_hybrid
        command -v hybrid_parser
        command -v trh
        perl -c "$(command -v tapir_hybrid)"
        perl -c "$(command -v hybrid_parser)"
        trh -h
        marker="$MIRNA_SHARED_ROOT/metadata/tapir_canpair_bounds_v1.sha256"
        [[ -f "$marker" && "$(wc -l < "$marker")" -eq 4 ]]
        [[ "$(sed -n "1s/ .*//p" "$marker")" == "$(sha256sum "$MIRNA_RUN_ROOT/modules/09_target_prediction/lib/install/patches/tapir_canpair_bounds.patch" | cut -d " " -f 1)" ]]
        [[ "$(tail -n +2 "$marker")" == "$(sha256sum "$(command -v trh)" "$(command -v tapir_hybrid)" "$(command -v hybrid_parser)")" ]]
        sha256sum "$(command -v trh)"' ;;
  esac
done

printf 'environment\tpackage\tversion\n' > "${version_file}"
for env_name in "${env_names[@]}"; do
  echo "FREEZE: ${env_name}"
  # 版本取自包管理器清单（含 mirna-qc 的 fastp）；sRNAminer 1.1.2 的 setup.py 仍标记 1.0.0。
  env_freeze "$env_name" "$state_dir" "$version_file"
done

# 全部所选环境成功后才登记共享版本；后续工程不依赖此次安装工程的 state。
shared_records="$MIRNA_SHARED_ROOT/metadata/environments"
mkdir -p "$shared_records"
for env_name in "${env_names[@]}"; do
  for f in $(env_freeze_files "$env_name"); do cp -p "$state_dir/$f" "$shared_records/"; done
done
cp -p "$version_file" "$shared_records/"

if [[ "$#" -eq 0 ]]; then
  echo "ALL ENVIRONMENTS VERIFIED AND FROZEN."
else
  echo "SELECTED ENVIRONMENTS VERIFIED AND FROZEN: ${env_names[*]}"
fi
echo "版本表：${version_file}；冻结记录（后端 ${env_backend}）：${state_dir} 与 ${shared_records}"
