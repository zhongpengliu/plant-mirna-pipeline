#!/usr/bin/env bash
# 仅在专用环境安装固定版本；原始源码和打补丁后的运行源码分开保存。
# 不依赖旧工程，不运行样例或数据预测；已有安装必须逐项通过核验才复用。
set -euo pipefail
script_dir="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
project_dir="$(cd -- "$script_dir/../../../.." && pwd)"
MIRNA_CONFIG_OPTIONAL=1 source "$project_dir/scripts/project.sh"
prefix="${CONDA_PREFIX:?请通过 mirna-mirnatarget 环境运行}"
[[ "${prefix##*/}" == mirna-mirnatarget ]] || { echo "拒绝写入其他环境：$prefix" >&2; exit 1; }
[[ -x "$prefix/bin/python" ]] || { echo "专用环境缺少 Python：$prefix/bin/python" >&2; exit 1; }
patch_file="$script_dir/patches/mirnatarget_runtime.patch"
helper="$script_dir/mirnatarget_source.py"
archive="$MIRNA_SHARED_ROOT/archives/targets/MiRNATarget-ea5d66e5c547bda2d171af0a9451b7d72a78ac44.tar.gz"
digest=7afafca67e5a4f6d8ef0f67cf898f9e4b494b9bd2f1df11dab175d6808126866
if [[ -f "$MIRNA_SHARED_ROOT/metadata/MiRNATarget.installation.json" ]] && \
   "$prefix/bin/python" "$helper" verify --shared "$MIRNA_SHARED_ROOT" --prefix "$prefix" --patch "$patch_file"; then
  echo "保留固定版本且源码、补丁和入口哈希一致的 MiRNATarget。"
  exit 0
fi
mkdir -p "$(dirname -- "$archive")"
if [[ ! -f "$archive" ]]; then
  curl -fL --retry 3 --connect-timeout 20 --output "$archive.partial" \
    https://codeload.github.com/jtremblay/MiRNATarget/tar.gz/ea5d66e5c547bda2d171af0a9451b7d72a78ac44
  printf '%s  %s\n' "$digest" "$archive.partial" | sha256sum -c -
  mv -- "$archive.partial" "$archive"
fi
printf '%s  %s\n' "$digest" "$archive" | sha256sum -c -
"$prefix/bin/python" "$helper" install --shared "$MIRNA_SHARED_ROOT" --prefix "$prefix" --patch "$patch_file"
echo "MiRNATarget 安装完成：$prefix/bin/mirnatarget-{parse-ssearch,score}；尚未运行预测。"
