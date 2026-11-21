#!/usr/bin/env bash
# 正式安装步骤：准备公共 Rfam 索引和 P2 入口，由模块 04 的 setup.sh 自动调用。
# 已核验的参考和索引直接复用；不删除或重建 Conda 环境。
set -euo pipefail
here="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
project_dir="$(cd -- "$here/../../.." && pwd)"
MIRNA_CONFIG_OPTIONAL=1 source "$project_dir/scripts/project.sh"
source_project="$project_dir"
if [[ $# -eq 2 && "$1" == --source-project ]]; then
    source_project="$(cd -- "$2" && pwd)"
elif [[ $# -gt 0 ]]; then
    echo "用法：bash prepare_mirdp2.sh [--source-project PATH]" >&2; exit 2
fi
tool="$(mirna_env mirna-mirdp2 bash -c 'readlink -f "$(command -v miRDP2-v1.1.4_pipeline.bash)"')"
[[ -f "$tool" ]] || { echo "mirna-mirdp2 缺少已安装 P2 引擎。" >&2; exit 1; }
ref="$MIRNA_SHARED_ROOT/references/rfam/15.1"
metadata="$MIRNA_SHARED_ROOT/metadata"
input="$source_project/modules/04_discovery/mirdp2/inputs"
mkdir -p "$ref" "$metadata" "$MIRNA_SHARED_ROOT/build" "$project_dir/logs/setup"
exec > >(tee "$project_dir/logs/setup/04_prepare_mirdp2.log") 2>&1
expected=ad689e4a65ed10504b97eb49aeb0a5c789e74f90b81153172ec60f36bb7fec3c
fasta="$ref/ncRNA_rfam15_1.fa.gz"
if [[ ! -f "$fasta" ]]; then
    packaged="$input/ncRNA_rfam15_1.fa.gz"
    [[ -f "$packaged" ]] || packaged="$project_dir/modules/04_discovery/mirdp2/inputs/ncRNA_rfam15_1.fa.gz"
    printf '%s  %s\n' "$expected" "$packaged" | sha256sum -c -
    cp -p "$packaged" "$fasta.partial"
    mv -- "$fasta.partial" "$fasta"
fi
printf '%s  %s\n' "$expected" "$fasta" | sha256sum -c -
for file in RFAM15_1_PROVENANCE.txt rfam15_1_selected_families.tsv rfam15_1_family.txt.gz; do
    packaged="$input/$file"
    [[ -f "$packaged" ]] || packaged="$project_dir/modules/04_discovery/mirdp2/inputs/$file"
    [[ ! -f "$packaged" || -e "$ref/$file" ]] || cp -p "$packaged" "$ref/$file"
done
suffixes=(1 2 3 4 rev.1 rev.2)
complete_index() {
    local prefix="$1" ext="$2" suffix
    for suffix in "${suffixes[@]}"; do [[ -s "$prefix.$suffix.$ext" ]] || return 1; done
}
# 检查既有索引确由当前四类 FASTA 生成；不凭六个文件存在就声称版本正确。
sequence_hash() {
    LC_ALL=C awk '/^>/ {if (seen) print seq; seq=""; seen=1; next} {gsub(/[[:space:]]/, ""); seq=seq toupper($0)} END {if (seen) print seq}' | sha256sum | cut -d ' ' -f 1
}
proof="$metadata/rfam15_1_index.sha256"
ext=ebwt
if [[ -s "$proof" ]]; then
    [[ "$(wc -l < "$proof")" -eq 7 ]] || { echo "Rfam 索引核验记录不完整：$proof" >&2; exit 1; }
    (cd "$MIRNA_SHARED_ROOT" && sha256sum -c "$proof")
    if complete_index "$ref/rfam_index" ebwtl; then ext=ebwtl; else complete_index "$ref/rfam_index" ebwt; fi
else
    # 已存在的公共文件没有证明时停止；不要覆盖可能被其他工程使用的索引。
    for suffix in "${suffixes[@]}"; do
        [[ ! -e "$ref/rfam_index.$suffix.ebwt" && ! -e "$ref/rfam_index.$suffix.ebwtl" ]] || {
            echo "共享索引存在但缺少核验记录，请检查：$ref" >&2; exit 1;
        }
    done
    stage="$(mktemp -d "$MIRNA_SHARED_ROOT/build/rfam15.1.XXXXXX")"
    source_hash="$(gzip -cd "$fasta" | sequence_hash)"
    adopted=0
    for prefix in "$input/rfam15_1_index/rfam_index" "$(dirname -- "$tool")/scripts/index/rfam_index"; do
        for candidate_ext in ebwt ebwtl; do
            if complete_index "$prefix" "$candidate_ext" && \
               inspected_hash="$(mirna_env mirna-mirdp2 bowtie-inspect "$prefix" | sequence_hash)" && \
               [[ "$inspected_hash" == "$source_hash" ]]; then
                ext="$candidate_ext"
                for suffix in "${suffixes[@]}"; do cp -pL "$prefix.$suffix.$ext" "$stage/rfam_index.$suffix.$ext"; done
                adopted=1
                break 2
            fi
        done
    done
    if [[ "$adopted" == 0 ]]; then
        gzip -cd "$fasta" > "$stage/reference.fa"
        mirna_env mirna-mirdp2 bowtie-build --threads "$MIRNA_THREADS" "$stage/reference.fa" "$stage/rfam_index"
        if complete_index "$stage/rfam_index" ebwtl; then ext=ebwtl; else complete_index "$stage/rfam_index" ebwt; fi
        inspected_hash="$(mirna_env mirna-mirdp2 bowtie-inspect "$stage/rfam_index" | sequence_hash)"
        [[ "$inspected_hash" == "$source_hash" ]] || { echo "新索引与已核验 FASTA 不一致。" >&2; exit 1; }
    fi
    for suffix in "${suffixes[@]}"; do mv -- "$stage/rfam_index.$suffix.$ext" "$ref/"; done
    (cd "$MIRNA_SHARED_ROOT" && sha256sum "references/rfam/15.1/ncRNA_rfam15_1.fa.gz" "references/rfam/15.1/"rfam_index.*."$ext") > "$proof.partial"
    mv -- "$proof.partial" "$proof"
    # 只删除本次临时解压文件；成品、证明和原工程文件均保留。
    [[ ! -f "$stage/reference.fa" ]] || rm -- "$stage/reference.fa"
    rmdir "$stage"
fi

old='seq="$results_folder/${filename}.ori.fa"'
new='seq="$results_folder/${filename}/${filename}.ori.fa"'
if grep -Fq "$old" "$tool"; then
    [[ "$(grep -Fc "$old" "$tool")" -eq 1 && ! -e "$tool.before_fastq_path_fix" ]] || {
        echo "P2 原程序或备份状态未知，停止修改：$tool" >&2; exit 1;
    }
    cp -p "$tool" "$tool.before_fastq_path_fix"
    cp -p "$tool" "$tool.patched"
    sed 's@seq="$results_folder/${filename}\.ori\.fa"@seq="$results_folder/${filename}/${filename}.ori.fa"@' "$tool.before_fastq_path_fix" > "$tool.patched"
    grep -Fq "$new" "$tool.patched"
    bash -n "$tool.patched"
    mv -- "$tool.patched" "$tool"
elif ! grep -Fq "$new" "$tool"; then
    echo "P2 程序没有预期的 FASTQ 路径声明，停止修改：$tool" >&2; exit 1
fi
# P2 固定读取环境 scripts/index；只在 00 中切换到稳定共享路径。
dest="$(dirname -- "$tool")/scripts/index"
backup="$metadata/mirdp2_previous_rfam_links.$(date +%Y%m%d_%H%M%S).$$"
mkdir -p "$dest"
for suffix in "${suffixes[@]}"; do
    path="$dest/rfam_index.$suffix.$ext"
    [[ ! -L "$path" || "$(readlink "$path")" != "$ref/rfam_index.$suffix.$ext" ]] || continue
    if [[ -e "$path" || -L "$path" ]]; then mkdir -p "$backup"; cp -a "$path" "$backup/"; fi
    ln -sfn "$ref/rfam_index.$suffix.$ext" "$path"
done
# 若曾使用另一种索引格式，先备份再移开，避免 Bowtie 自动选到旧格式。
other_ext=ebwtl
[[ "$ext" != ebwtl ]] || other_ext=ebwt
for suffix in "${suffixes[@]}"; do
    path="$dest/rfam_index.$suffix.$other_ext"
    if [[ -e "$path" || -L "$path" ]]; then
        mkdir -p "$backup"
        mv -- "$path" "$backup/"
    fi
done
sha256sum "$tool" > "$metadata/mirdp2_fastq_path.sha256"
echo "P2 已准备：原有环境保留，Rfam 15.1 指向稳定共享目录。"
