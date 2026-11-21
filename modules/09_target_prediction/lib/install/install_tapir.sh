#!/usr/bin/env bash
# 在 mirna-tapir 内编译作者修改的 trh，安装 TAPIR-hybrid 的三个入口。
# 输入：固定提交的官方源码包（缺少则联网下载）和单行数组补丁。输出：bin/ 和来源哈希。
# 不安装 tapir_fasta，不修改作者的序列评分参数，也不运行数据。
# 首次安装就编译修正版；之后只在当前环境程序及补丁哈希一致时保留。
set -euo pipefail

script_dir="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
project_dir="$(cd -- "$script_dir/../../../.." && pwd)"
MIRNA_CONFIG_OPTIONAL=1 source "$project_dir/scripts/project.sh"
prefix="${CONDA_PREFIX:?请通过 mirna-tapir 环境运行}"
[[ "${prefix##*/}" == mirna-tapir ]] || { echo "拒绝写入其他环境：$prefix" >&2; exit 1; }
archive="$MIRNA_SHARED_ROOT/archives/targets/tapir-20df2c0f4b134c0668a0afa3d90b750c0f8cbf28.tar.gz"
build_dir="$MIRNA_SHARED_ROOT/build/tapir-20df2c0"
patch_file="$script_dir/patches/tapir_canpair_bounds.patch"
marker="$MIRNA_SHARED_ROOT/metadata/tapir_canpair_bounds_v1.sha256"

# 兼容已有服务器：只有旧工程证明核验通过，才登记为共享安装。
if [[ ! -f "$marker" && -f "$project_dir/state/tapir_canpair_bounds_v1.sha256" ]]; then
  if ! bash "$project_dir/scripts/register_existing.sh" --tapir-only; then
    echo "旧 TAPIR 证明未通过，将从固定官方源码编译修正版。"
  fi
fi

[[ -f "$patch_file" ]] || { echo "安装包缺少 TAPIR 补丁：$patch_file" >&2; exit 1; }
# 核对三个实际入口与本工程补丁；共享证明使用补丁哈希，避免依赖旧工程路径。
if [[ -x "$prefix/bin/tapir_hybrid" && -x "$prefix/bin/hybrid_parser" && -x "$prefix/bin/trh" && -f "$marker" ]] && \
   [[ "$(wc -l < "$marker")" -eq 4 ]] && \
   [[ "$(sha256sum "$patch_file" | cut -d ' ' -f 1)" == "$(sed -n '1s/ .*//p' "$marker")" ]] && \
   [[ "$(tail -n +2 "$marker")" == "$(sha256sum "$prefix/bin/trh" "$prefix/bin/tapir_hybrid" "$prefix/bin/hybrid_parser")" ]]; then
  echo "保留已修复且哈希一致的 TAPIR-hybrid：$prefix/bin/tapir_hybrid"
  exit 0
fi

# 直接从作者仓库下载，不依赖旧工程中的源码包。
mkdir -p "$(dirname -- "$archive")"
if [[ ! -f "$archive" && -f "$project_dir/software/target_tools_sources/${archive##*/}" ]]; then
  cached="$project_dir/software/target_tools_sources/${archive##*/}"
  printf '54acec2b049b2ace496c296dd5d700845c3dd0ab410a605f59b8bad723ee7671  %s\n' "$cached" | sha256sum -c -
  cp -p "$cached" "$archive"
fi
if [[ ! -f "$archive" ]]; then
  curl -fL --retry 3 --connect-timeout 20 --output "$archive.partial" \
    https://codeload.github.com/erbon7/tapir/tar.gz/20df2c0f4b134c0668a0afa3d90b750c0f8cbf28
  echo "54acec2b049b2ace496c296dd5d700845c3dd0ab410a605f59b8bad723ee7671  $archive.partial" | sha256sum -c -
  mv -- "$archive.partial" "$archive"
fi
echo "54acec2b049b2ace496c296dd5d700845c3dd0ab410a605f59b8bad723ee7671  $archive" | sha256sum -c -
mkdir -p "$build_dir" "$prefix/bin" "$MIRNA_SHARED_ROOT/metadata"
tar -xzf "$archive" -C "$build_dir" --strip-components=1

# 原压缩包不改；仅对解压副本应用补丁，不改变 ALPHASIZE 或能量/评分规则。
# 用已有 Perl 精确替换，无须向旧环境追加 patch 软件包。
header="$build_dir/src/src_trh/energy.h"
old_decl="$(sed -n 's/^-char /char /p' "$patch_file")"
new_decl="$(sed -n 's/^+char /char /p' "$patch_file")"
[[ -n "$old_decl" && -n "$new_decl" ]] || { echo "补丁格式不正确。" >&2; exit 1; }
[[ "$(grep -Fxc "$old_decl" "$header")" == 1 ]] || { echo "源码声明与补丁不符，停止编译。" >&2; exit 1; }
TAPIR_OLD_DECL="$old_decl" TAPIR_NEW_DECL="$new_decl" perl -pi -e 's/^\Q$ENV{TAPIR_OLD_DECL}\E$/$ENV{TAPIR_NEW_DECL}/' "$header"
grep -Fxq "$new_decl" "$header"
echo "已应用本项目补丁：配对表扩为 6×6，覆盖 X=5；正常安装将编译此修正版源码。"

# -B 强制重编译，绝不使用归档自带旧二进制；-fcommon 兼容旧 C 的共享全局变量。
# 不使用原 Makefile 的 -static，避免要求系统静态库。
compiler="${CC:-x86_64-conda-linux-gnu-gcc}"
make -B -C "$build_dir/src/src_trh" CC="$compiler" CFLAGS='-O2 -std=gnu89 -fcommon'
install -m 0755 "$build_dir/src/src_trh/trh" "$build_dir/src/tapir_hybrid" "$build_dir/src/hybrid_parser" "$prefix/bin/"
sha256sum "$archive" "$patch_file" "$header" "$prefix/bin/trh" "$prefix/bin/tapir_hybrid" "$prefix/bin/hybrid_parser" > "$MIRNA_SHARED_ROOT/metadata/tapir_source_and_binary.sha256"
# 只有修复编译及安装成功后才记录标记，不能凭旧 trh 文件存在就跳过修复。
{ printf '%s  tapir_canpair_bounds.patch\n' "$(sha256sum "$patch_file" | cut -d ' ' -f 1)"; sha256sum "$prefix/bin/trh" "$prefix/bin/tapir_hybrid" "$prefix/bin/hybrid_parser"; } > "$marker"
echo "TAPIR-hybrid 安装完成：$prefix/bin/tapir_hybrid"
