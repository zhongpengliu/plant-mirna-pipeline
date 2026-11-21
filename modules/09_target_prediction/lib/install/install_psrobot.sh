#!/usr/bin/env bash
# 在 mirna-psrobot 内编译官方靶标程序；不使用会修改 .bashrc 的 make install。
# 输入：官方源码包。输出：独立的内存边界修复版，不替换旧版本使用的 psRobot_tar。
set -euo pipefail

script_dir="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
project_dir="$(cd -- "$script_dir/../../../.." && pwd)"
MIRNA_CONFIG_OPTIONAL=1 source "$project_dir/scripts/project.sh"
prefix="${CONDA_PREFIX:?请通过 mirna-psrobot 环境运行}"
[[ "${prefix##*/}" == mirna-psrobot ]] || { echo "拒绝写入其他环境：$prefix" >&2; exit 1; }
archive="$MIRNA_SHARED_ROOT/archives/targets/psRobot_v1.2.tar.gz"
binary="$prefix/bin/psRobot_tar_bounds_v1"
patch_file="$script_dir/patches/psrobot_tar_bounds_v1.patch"

if [[ -x "$binary" ]]; then
  echo "保留已有修复版：$binary"
  exit 0
fi
# 直接从作者网站下载，不查找旧工程；下载完整并核对后才使用。
mkdir -p "$(dirname -- "$archive")"
if [[ ! -f "$archive" && -f "$project_dir/software/target_tools_sources/psRobot_v1.2.tar.gz" ]]; then
  cached="$project_dir/software/target_tools_sources/psRobot_v1.2.tar.gz"
  printf 'e8f0aa76b4b4addb03449a66a71d531327d4edf36ca8e623c006cf66beae7102  %s\n' "$cached" | sha256sum -c -
  cp -p "$cached" "$archive"
fi
if [[ ! -f "$archive" ]]; then
  curl -fL --retry 3 --connect-timeout 20 --output "$archive.partial" \
    https://omicslab.genetics.ac.cn/psRobot/program/WebServer/psRobot_v1.2.tar.gz
  echo "e8f0aa76b4b4addb03449a66a71d531327d4edf36ca8e623c006cf66beae7102  $archive.partial" | sha256sum -c -
  mv -- "$archive.partial" "$archive"
fi
echo "e8f0aa76b4b4addb03449a66a71d531327d4edf36ca8e623c006cf66beae7102  $archive" | sha256sum -c -
mkdir -p "$MIRNA_SHARED_ROOT/build" "$prefix/bin" "$MIRNA_SHARED_ROOT/metadata"
build_dir="$(mktemp -d "$MIRNA_SHARED_ROOT/build/psRobot_v1.2_bounds_v1.XXXXXX")"
tar -xzf "$archive" -C "$build_dir" --strip-components=1
cd "$build_dir"
patch -p1 < "$patch_file"

# GNU89/ctype.h 是旧 C 源码的编译兼容设置；OpenMP 保留作者的并行实现。
compiler="${CC:-x86_64-conda-linux-gnu-gcc}"
make -B cc="$compiler" CFLAGS='-std=gnu89 -include ctype.h -fopenmp' _psRobot_tar
installed="$(mktemp "$prefix/bin/.psRobot_tar_bounds_v1.XXXXXX")"
install -m 0755 psRobot_tar "$installed"
mv -f -- "$installed" "$binary"
sha256sum "$archive" "$patch_file" "$binary" > "$MIRNA_SHARED_ROOT/metadata/psrobot_bounds_v1_source_and_binary.sha256"
echo "psRobot_tar 安装完成：$binary"
