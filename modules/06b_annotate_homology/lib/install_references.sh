#!/usr/bin/env bash
# 06b 参考库安装（登录节点，可联网；由本模块 setup.sh 调用）：按 config.yaml 的 homology.databases
# 把 miRBase 与 PmiREN 放到 $MIRNA_SHARED_ROOT/references/（多工程共用；计算节点只读）。已就绪则只核验，不重下。
#   --check   只核验，不下载
set -euo pipefail
here="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
root="$(cd -- "$here/../../.." && pwd)"
MIRNA_CONFIG_OPTIONAL=1 source "$root/scripts/project.sh"
check=0; [[ "${1:-}" != --check ]] || check=1
refs="$MIRNA_SHARED_ROOT/references"
py() { mirna_env mirna-core python3 "$@"; }
databases="$(py "$root/scripts/pipeline_config.py" get homology.databases --default '[mirbase, pmiren]')"

if [[ "$databases" == *mirbase* ]]; then
    ver="${MIRNA_MIRBASE_VERSION:-23.1}"
    mature="${MIRNA_MIRBASE_MATURE:-$refs/mirbase/$ver/mature_viridiplantae.fa.gz}"
    if [[ -s "$mature" ]]; then
        echo "miRBase $ver 已就绪：$mature"
    elif (( check )) || [[ "$mature" != "$refs/"* ]]; then
        echo "缺少 miRBase：$mature（共享目录外的路径请自行准备）" >&2; exit 1
    else
        bash "$root/scripts/download_references.sh" --mirbase-only --mirbase-version "$ver" --dest "$refs"
    fi
fi

if [[ "$databases" == *pmiren* ]]; then
    ver="$(py "$root/scripts/pipeline_config.py" get homology.pmiren.version --default 3.1)"
    dir="$refs/pmiren/$ver" archive="$refs/pmiren/$ver/FTP_download.tar.gz"
    if [[ -s "$dir/release.tsv" ]]; then
        (cd "$dir" && awk -F'\t' '$1 ~ /^sha256:/ {print $2 "  " substr($1, 8)}' release.tsv | sha256sum --quiet -c -)
        echo "PmiREN $ver 已就绪（文件 SHA256 核验通过）：$dir"
    elif (( check )); then
        echo "缺少 PmiREN $ver：$dir；在登录节点运行 bash modules/06b_annotate_homology/setup.sh" >&2; exit 1
    else
        mkdir -p "$dir"
        url_used=""
        if [[ ! -s "$archive" ]]; then
            # 发布表（scripts/mirna_reference.py）中的地址依次尝试；断点续传，校验在整理步骤中做
            for url in $(py -c "import sys; sys.path.insert(0, '$root/scripts'); import mirna_reference as m; print(*m.PMIREN_RELEASES['$ver']['urls'])"); do
                echo "下载 PmiREN $ver：$url"
                if curl -fL --retry 5 --retry-delay 10 -C - -o "$archive.part" "$url"; then
                    mv -- "$archive.part" "$archive"; url_used="$url"; break
                fi
            done
            [[ -s "$archive" ]] || { echo "PmiREN 下载失败（地址均不可达）；可手动把 FTP_download.tar.gz 放到 $dir 后重跑" >&2; exit 1; }
        fi
        py "$here/build_pmiren.py" --version "$ver" --archive "$archive" --dest "$dir" --url "$url_used"
    fi
fi
