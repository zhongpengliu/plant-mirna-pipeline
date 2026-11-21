#!/usr/bin/env bash
# 联网补齐两个共享源码目录；不创建环境，不查找旧工程，不需要 git clone。
# 固定官方提交，避免重复安装时悄悄更换版本；不下载未使用的 sPARTA 等子模块。
set -euo pipefail

project_dir="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/../../.." && pwd)"
cd "$project_dir"
MIRNA_CONFIG_OPTIONAL=1 source "$project_dir/scripts/project.sh"
mkdir -p "$MIRNA_SHARED_ROOT"/{sources,metadata,archives/sources} logs/setup
exec > >(tee logs/setup/04_install_sources.log) 2>&1

download_source() {
    local name="$1" repo="$2" commit="$3" entry="$4"
    local url="https://codeload.github.com/$repo/tar.gz/$commit"
    local archive="$MIRNA_SHARED_ROOT/archives/sources/$name-$commit.tar.gz" stage
    local dest="$MIRNA_SHARED_ROOT/sources/$name" proof="$MIRNA_SHARED_ROOT/metadata/$name.source.sha256"

    # 当前工程中入口完整的源码不重复下载；未重新下载就不冒称已核验版本。
    if [[ -f "$dest/$entry" && -s "$proof" ]]; then
        (cd "$dest" && sha256sum -c "$proof")
        echo "保留已登记源码：$dest"
        return
    fi
    if [[ -f "$project_dir/software/$name/$entry" && ! -e "$dest" ]]; then
        bash "$project_dir/scripts/register_existing.sh" --sources-only
        [[ -f "$dest/$entry" && -s "$proof" ]] && return
    fi
    [[ ! -e "$dest" ]] || { echo "共享源码未通过登记核验，请先检查：$dest" >&2; exit 1; }

    # 下载、解压均成功后才替换目录；断网时不会把半包当作安装成功。
    echo "从官方地址下载 ${name}：$url"
    curl -fL --retry 3 --connect-timeout 20 --output "$archive.partial" "$url"
    stage="$(mktemp -d "$MIRNA_SHARED_ROOT/sources/.$name.XXXXXX")"
    tar -xzf "$archive.partial" -C "$stage" --strip-components=1
    [[ -f "$stage/$entry" ]] || { echo "源码包缺少入口：$entry" >&2; exit 1; }
    mv -- "$stage" "$dest"
    mv -- "$archive.partial" "$archive"
    (cd "$dest" && find . -type f -exec sha256sum {} + | LC_ALL=C sort) > "$proof"
    sha256sum "$archive" > "$MIRNA_SHARED_ROOT/metadata/$name.archive.sha256"
    printf '%s\t%s\t%s\n' "$name" "$url" "$commit" > "$MIRNA_SHARED_ROOT/metadata/$name.origin.tsv"
}

# miRador 主程序；环境 YAML 只安装其 Python、Bowtie 等依赖。
download_source miRador rkweku/miRador c68c1536ce272f49d7803044e1120b7e3cc23345 miRador/__main__.py
# P2 辅助脚本；P2 预测主程序已由 mirna-mirdp2 环境安装。
download_source miRDeep-P2_pipeline TF-Chan-Lab/miRDeep-P2_pipeline a5311b70822eaf7f21bc611dcf9db5b89998ded1 script/parse_miRDP2_prediction.pl

echo "源码准备完成；没有创建环境或运行预测。"
