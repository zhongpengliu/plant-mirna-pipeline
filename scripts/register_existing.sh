#!/usr/bin/env bash
# 一次登记旧工程的可复用资源；只复制，不删除原件，不重建 Conda 环境。
set -euo pipefail
here="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
project_dir="$(cd -- "$here/.." && pwd)"
MIRNA_CONFIG_OPTIONAL=1 source "$project_dir/scripts/project.sh"
source_project="$project_dir"
mode=all
while [[ $# -gt 0 ]]; do
    case "$1" in
        --source-project) [[ $# -ge 2 ]] || exit 2; source_project="$(cd -- "$2" && pwd)"; shift 2 ;;
        --sources-only) mode=sources; shift ;;
        --tapir-only) mode=tapir; shift ;;
        *) echo "用法：bash scripts/register_existing.sh [--source-project PATH]" >&2; exit 2 ;;
    esac
done
mkdir -p "$MIRNA_SHARED_ROOT"/{sources,metadata,archives/targets,build}
missing_sources=0

register_source() {
    local name="$1" entry="$2" src="$source_project/software/$1" dest="$MIRNA_SHARED_ROOT/sources/$1" proof
    proof="$MIRNA_SHARED_ROOT/metadata/$name.source.sha256"
    if [[ -e "$dest" ]]; then
        [[ -f "$dest/$entry" && -s "$proof" ]] || { echo "共享源码缺少登记记录：$dest" >&2; exit 1; }
        (cd "$dest" && sha256sum -c "$proof")
        return
    fi
    [[ -f "$src/$entry" ]] || { echo "未找到可登记源码，跳过：$src"; missing_sources=1; return; }
    local stage
    stage="$(mktemp -d "$MIRNA_SHARED_ROOT/sources/.$name.XXXXXX")"
    # 解引用文件和目录链接，避免共享副本继续依赖旧工程中的目标。
    cp -pRL "$src/." "$stage/"
    # 入口存在和内容哈希确认复制完整；本地文件不冒称已核验官方提交。
    (cd "$src" && find -L . -type f -exec sha256sum {} + | LC_ALL=C sort) > "$proof.partial"
    (cd "$stage" && sha256sum -c "$proof.partial")
    mv -- "$stage" "$dest"
    mv -- "$proof.partial" "$proof"
    printf 'adopted_from\t%s\nversion_verification\tlocal-content-only\n' "$src" > "$MIRNA_SHARED_ROOT/metadata/$name.origin.tsv"
    echo "已复制登记：$src → ${dest}（原件保留）"
}

register_tapir() {
    local old="$source_project/state/tapir_canpair_bounds_v1.sha256"
    local marker="$MIRNA_SHARED_ROOT/metadata/tapir_canpair_bounds_v1.sha256"
    local patch_file="$project_dir/modules/09_target_prediction/lib/install/patches/tapir_canpair_bounds.patch"
    local prefix="${CONDA_PREFIX:-}" name path hash recorded
    [[ -f "$old" ]] || return 0
    if [[ "${prefix##*/}" != mirna-tapir ]]; then
        # pixi 与 micromamba 的环境目录名都等于环境名（…/envs/mirna-tapir）
        prefix="$(mirna_env mirna-tapir bash -c 'printf "%s" "$CONDA_PREFIX"')" || return 0
    fi
    [[ "${prefix##*/}" == mirna-tapir && -f "$patch_file" ]] || return 1
    if [[ -f "$marker" && -x "$prefix/bin/trh" && -x "$prefix/bin/tapir_hybrid" && -x "$prefix/bin/hybrid_parser" ]] && \
       [[ "$(wc -l < "$marker")" -eq 4 ]] && \
       [[ "$(sed -n '1s/ .*//p' "$marker")" == "$(sha256sum "$patch_file" | cut -d ' ' -f 1)" ]] && \
       [[ "$(tail -n +2 "$marker")" == "$(sha256sum "$prefix/bin/trh" "$prefix/bin/tapir_hybrid" "$prefix/bin/hybrid_parser")" ]]; then
        echo "共享 TAPIR 证明与当前三个入口一致。"
        return
    fi
    [[ "$(wc -l < "$old")" -eq 4 ]] || { echo "旧 TAPIR 证明格式未知，未登记。" >&2; return 1; }
    # 只接受旧证明里对应补丁和三个当前实际文件的哈希；旧路径可不同。
    for name in tapir_canpair_bounds.patch trh tapir_hybrid hybrid_parser; do
        if [[ "$name" == *.patch ]]; then path="$patch_file"; else path="$prefix/bin/$name"; [[ -x "$path" ]] || return 1; fi
        hash="$(sha256sum "$path" | cut -d ' ' -f 1)"
        recorded="$(awk -v name="$name" '{p=substr($0,67); sub(/^.*\//,"",p); if(p==name) print $1}' "$old")"
        [[ "$hash" == "$recorded" ]] || { echo "旧 TAPIR 证明与当前 $name 不符，未登记。" >&2; return 1; }
    done
    { printf '%s  tapir_canpair_bounds.patch\n' "$(sha256sum "$patch_file" | cut -d ' ' -f 1)"; sha256sum "$prefix/bin/trh" "$prefix/bin/tapir_hybrid" "$prefix/bin/hybrid_parser"; } > "$marker.partial"
    mv -- "$marker.partial" "$marker"
    echo "TAPIR 三个入口及补丁已核验，已登记共享证明。"
}

if [[ "$mode" != tapir ]]; then
    register_source miRador miRador/__main__.py
    register_source miRDeep-P2_pipeline script/parse_miRDP2_prediction.pl
    for archive in psRobot_v1.2.tar.gz tapir-20df2c0f4b134c0668a0afa3d90b750c0f8cbf28.tar.gz; do
        src="$source_project/software/target_tools_sources/$archive"
        [[ -f "$src" ]] || continue
        case "$archive" in
            psRobot*) expected=e8f0aa76b4b4addb03449a66a71d531327d4edf36ca8e623c006cf66beae7102 ;;
            tapir*) expected=54acec2b049b2ace496c296dd5d700845c3dd0ab410a605f59b8bad723ee7671 ;;
        esac
        printf '%s  %s\n' "$expected" "$src" | sha256sum -c -
        dest="$MIRNA_SHARED_ROOT/archives/targets/$archive"
        if [[ -e "$dest" ]]; then printf '%s  %s\n' "$expected" "$dest" | sha256sum -c -; else cp -p "$src" "$dest"; fi
    done
fi
if [[ "$mode" != sources ]]; then register_tapir; fi
if [[ "$mode" == all ]]; then
    [[ "$missing_sources" == 0 ]] || { echo "缺少源码，登记不完整；请先运行 bash setup.sh 04。" >&2; exit 1; }
    bash "$project_dir/modules/04_discovery/lib/prepare_mirdp2.sh" --source-project "$source_project"
fi
echo "本次可用资源登记结束；原工程文件和已有环境均保留。本入口不代表所有软件均已安装，请使用 bash scripts/verify_envs.sh 核验。"
