#!/usr/bin/env bash
# 安装期函数（setup.sh、各模块 setup.sh、scripts/verify_envs.sh 使用）：pixi 下载、环境创建 / 冻结。
# 按 MIRNA_ENV_BACKEND（默认 pixi）分两种实现；运行期的工具调用统一走 scripts/mirna_env.sh 的 mirna_env。
# 环境清单唯一来源：envs/*.yml（pixi.toml 由 scripts/pixi_manifest.py 从同一批文件生成）。
# 使用前须已 source scripts/project.sh（提供 mirna_env 与 MIRNA_* 变量）。
_env_root="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)"
env_backend="${MIRNA_ENV_BACKEND:-pixi}"
read -r pixi_workspace pixi_manifest _pixi_bin _pixi_root < <(_mirna_pixi_paths)

case "$env_backend" in
    pixi)
        [[ -f "$pixi_manifest" && -f "$pixi_workspace/pixi.lock" ]] || { echo "ERROR: 缺少 $pixi_manifest 或同目录 pixi.lock。" >&2; exit 1; } ;;
    micromamba)
        env_solver=""
        for _candidate in micromamba mamba conda; do
            if command -v "$_candidate" >/dev/null 2>&1; then env_solver="$_candidate"; break; fi
        done
        [[ -n "$env_solver" ]] || { echo "ERROR: micromamba, mamba, or conda is required." >&2; exit 1; } ;;
    *) echo "ERROR: 安装与冻结只支持 MIRNA_ENV_BACKEND=pixi|micromamba（当前 ${env_backend}）。" >&2; exit 1 ;;
esac

# 固定版本 pixi 下载到工作流目录内（$MIRNA_PIXI_ROOT/bin/pixi，默认 tools/pixi/bin/pixi）；已有且校验一致时直接复用。
# 只在可联网的登录节点；不写 ~/.pixi、不改 PATH。离线：MIRNA_PIXI_ARCHIVE=<事先下载的同一压缩包>。
install_pixi() {
    local version=0.84.2 asset=pixi-x86_64-unknown-linux-musl.tar.gz stage
    local archive_sha256=6d2a576bde0a7b26533a068fec0aea6e4ee21c36668efc1dc73fce90110906ae
    local binary_sha256=32523b4d1f43ca1583579252bbf7f977f83e4ce16f1333225379ece9f46bff0c
    local url="https://github.com/prefix-dev/pixi/releases/download/v${version}/${asset}"
    if [[ -x "$_pixi_bin" ]] && echo "$binary_sha256  $_pixi_bin" | sha256sum -c --status; then return 0; fi
    [[ "$(uname -s)/$(uname -m)" == Linux/x86_64 ]] || { echo "固定的 pixi 版本仅为 Linux x86_64 准备。" >&2; return 1; }
    mkdir -p "$_pixi_root/bin" "$_pixi_root/home" "$_pixi_root/cache"
    stage="$(mktemp -d "$_pixi_root/.pixi-download.XXXXXX")"
    if [[ -n "${MIRNA_PIXI_ARCHIVE:-}" ]]; then cp -- "$MIRNA_PIXI_ARCHIVE" "$stage/$asset"
    else echo "下载 pixi ${version}：$url"; curl -fL --retry 3 --connect-timeout 20 -o "$stage/$asset" "$url"; fi
    echo "$archive_sha256  $stage/$asset" | sha256sum -c - && tar -xzf "$stage/$asset" -C "$stage" pixi \
        && echo "$binary_sha256  $stage/pixi" | sha256sum -c - && chmod 0755 "$stage/pixi" && mv -f -- "$stage/pixi" "$_pixi_bin" \
        || { rm -rf -- "$stage"; return 1; }
    rm -rf -- "$stage"
    echo "pixi ${version} 已装到工作流内：$_pixi_bin（PIXI_HOME、缓存在 $_pixi_root）"
}

# envs/*.yml → 环境名（按文件名排序）；带参数时只输出这些 YAML 的环境名
env_name_of() { awk '/^name:/ {print $2; exit}' "$_env_root/envs/$1"; }
all_env_files() { (cd "$_env_root/envs" && ls -1 ./*.yml | sed 's#^\./##'); }
all_env_names() { local f; for f in $(all_env_files); do env_name_of "$f"; done; }
env_file_of() { local f; f="$(grep -lx "name: $1" "$_env_root"/envs/*.yml)" && echo "${f##*/}"; }

# 创建环境（参数：环境名，如 mirna-qc）；已存在时不删除、不更新（pixi 只按 pixi.lock 补齐缺失的环境，不重新求解）。
env_create() {
    local env_name env_file log_file
    for env_name; do   # 先核对全部名字，拼错时不创建任何环境
        env_file_of "$env_name" >/dev/null || { echo "ERROR: unknown environment: $env_name（见 envs/*.yml）" >&2; return 1; }
    done
    mkdir -p "$_env_root/logs/setup"
    [[ "$env_backend" != pixi ]] || install_pixi
    for env_name; do
        env_file="$(env_file_of "$env_name")"
        log_file="$_env_root/logs/setup/create_env.${env_name}.log"
        if [[ "$env_backend" == pixi ]]; then
            # 按 pixi.lock 安装（--frozen 不重新求解）；包缓存在工作流目录内，之后可离线重建（setup.sh --rebuild）
            echo "INSTALL: ${env_name} from pixi.lock"
            mirna_pixi install --frozen --manifest-path "$pixi_manifest" -e "$env_name" 2>&1 | tee "$log_file"
            pixi_bioc_data "$env_name"
        elif "$env_solver" env list | awk -v name="$env_name" '$1 == name {found=1} END {exit !found}'; then
            echo "SKIP: ${env_name} already exists; it will be verified but not changed."
        else
            echo "CREATE: ${env_name} from envs/${env_file}"
            # YAML 列出 defaults 的环境（mirna-mirador）需 flexible 频道优先级，与 pixi.toml 的 channel-priority=disabled 对应
            if grep -qE '^\s*-\s*defaults\s*$' "$_env_root/envs/$env_file"; then
                CONDA_CHANNEL_PRIORITY=flexible "$env_solver" env create --yes --file "$_env_root/envs/$env_file" 2>&1 | tee "$log_file"
            else
                "$env_solver" env create --yes --file "$_env_root/envs/$env_file" 2>&1 | tee "$log_file"
            fi
        fi
    done
}

# Bioconductor 数据包（GO.db、GenomeInfoDbData）的 conda 包只含下载脚本：post-link 时才从 Bioconductor 下载数据。
# 这里把数据包按 conda 记录的 URL 与 md5 存入目录内缓存（$MIRNA_PIXI_ROOT/cache/bioc-data），
# 并在环境里缺少时从缓存安装，使离线重建（setup.sh --rebuild）也得到完整的 R 环境。
pixi_bioc_data() {
    local env_name="$1" prefix="$pixi_workspace/.pixi/envs/$1" cache="$_pixi_root/cache/bioc-data" hook id fn md5 url
    local json="$prefix/share/bioconductor-data-packages/dataURLs.json"
    compgen -G "$prefix/bin/.bioconductor-*-post-link.sh" >/dev/null || return 0
    mkdir -p "$cache"
    for hook in "$prefix"/bin/.bioconductor-*-post-link.sh; do
        id="$(awk '/installBiocDataPackage.sh/ {gsub(/"/, "", $2); print $2}' "$hook")"
        fn="$(mirna_env "$env_name" yq -r ".\"$id\".fn" "$json")"
        md5="$(mirna_env "$env_name" yq -r ".\"$id\".md5" "$json")"
        if ! echo "$md5  $cache/$fn" | md5sum -c --status 2>/dev/null; then
            for url in $(mirna_env "$env_name" yq -r ".\"$id\".urls[]" "$json"); do
                curl -fsSL --retry 2 -o "$cache/$fn.partial" "$url" && echo "$md5  $cache/$fn.partial" | md5sum -c --status \
                    && mv -f "$cache/$fn.partial" "$cache/$fn" && break
            done
            [[ -f "$cache/$fn" ]] || { echo "ERROR: 无法获取 Bioconductor 数据包 $fn（需联网或预先放入 $cache）。" >&2; return 1; }
        fi
        if [[ ! -f "$prefix/lib/R/library/${fn%%_*}/DESCRIPTION" ]]; then
            echo "从目录内缓存安装 Bioconductor 数据包：$fn"
            mirna_env "$env_name" R CMD INSTALL --library="$prefix/lib/R/library" "$cache/$fn"
        fi
    done
}

# 冻结一个环境到目录：<env>.packages.txt（包清单）+ 后端锁（pixi：pixi.lock；micromamba：explicit + full.yml）；
# 并向版本表追加 environment\tpackage\tversion。
env_freeze() {
    local env_name="$1" out_dir="$2" version_file="$3"
    if [[ "$env_backend" == pixi ]]; then
        cp -p "$pixi_manifest" "$pixi_workspace/pixi.lock" "$out_dir/"
    else
        "$env_solver" list -n "$env_name" --explicit > "$out_dir/$env_name.explicit.txt"
        "$env_solver" env export -n "$env_name" > "$out_dir/$env_name.full.yml"
    fi
    mirna_env_list "$env_name" > "$out_dir/$env_name.packages.txt"
    awk -v env="$env_name" 'NF >= 2 && $1 !~ /^#/ && $2 ~ /^[0-9]/ {print env "\t" $1 "\t" $2}' \
        "$out_dir/$env_name.packages.txt" >> "$version_file"
}

# 冻结产物文件名（供复制到共享记录）
env_freeze_files() {
    local env_name="$1"
    if [[ "$env_backend" == pixi ]]; then echo "$env_name.packages.txt pixi.toml pixi.lock"
    else echo "$env_name.packages.txt $env_name.explicit.txt $env_name.full.yml"; fi
}
