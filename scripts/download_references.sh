#!/usr/bin/env bash
# 下载 / 构建 03b 与 06b 需要的公共参考：
#   - miRBase CURRENT（默认 23.1）mature.fa(.gz)、organisms.txt(.gz)、mature_viridiplantae.fa(.gz)
#   - Rfam CURRENT（15.1）四类 ncRNA 排除库 ncRNA_rfam15_1.fa.gz（与 miRDeep-P2 同口径）
#
# 默认写入工程内 references/；可用 --install-shared 同步到 $MIRNA_SHARED_ROOT/references/。
# 大型 FASTA 不随改进代码包分发；请用本脚本生成，或解压配套的 references tar。
set -euo pipefail

usage() {
  cat <<'USAGE'
用法：bash scripts/download_references.sh [选项]

选项：
  --dest DIR              参考根目录（默认：<工程根>/references）
  --mirbase-only          只下载 miRBase
  --rfam-only             只构建 Rfam 15.1 四类排除库
  --mirbase-version VER   miRBase 版本目录名（默认 23.1；可用 22.1 作历史对照）
  --install-shared        同步到 $MIRNA_SHARED_ROOT/references/
  --jobs N                Rfam 家族并行下载数（默认 4，上限 8；EBI 会拒绝过多并发连接）
  --force                 强制重下 / 重建
  -h, --help              显示帮助

下载工具：默认用 wget（需 GNU wget；单个大文件显示 wget 进度条，844 个家族显示一条总进度条）。
  没有 wget 时会报错；可设 MIRNA_DOWNLOADER=curl 临时改用 curl（无进度条美化）。
镜像：可设 RFAM_FASTA_BASE=<镜像URL>/fasta_files 覆盖默认 EBI 地址。

示例：
  bash scripts/download_references.sh --install-shared
  bash scripts/download_references.sh --mirbase-only
  bash scripts/download_references.sh --mirbase-version 22.1 --mirbase-only   # 可选历史回退
USAGE
}

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_ROOT="$(cd "$SCRIPT_DIR/.." && pwd)"
DEST="${PROJECT_ROOT}/references"
DO_MIRBASE=1
DO_RFAM=1
INSTALL_SHARED=0
JOBS=4
JOBS_MAX=8
FORCE=0
MIRBASE_VERSION="23.1"

while [[ $# -gt 0 ]]; do
  case "$1" in
    --dest) DEST="$(mkdir -p "$2" && cd "$2" && pwd)"; shift 2 ;;
    --mirbase-only) DO_RFAM=0; shift ;;
    --rfam-only) DO_MIRBASE=0; shift ;;
    --mirbase-version) MIRBASE_VERSION="$2"; shift 2 ;;
    --install-shared) INSTALL_SHARED=1; shift ;;
    --jobs) JOBS="$2"; shift 2 ;;
    --force) FORCE=1; shift ;;
    -h|--help) usage; exit 0 ;;
    *) echo "未知参数：$1" >&2; usage >&2; exit 2 ;;
  esac
done

if ! [[ "$JOBS" =~ ^[0-9]+$ ]] || [[ "$JOBS" -lt 1 ]]; then
  echo "ERROR: --jobs 需为正整数（收到：$JOBS）" >&2; exit 2
fi
if [[ "$JOBS" -gt "$JOBS_MAX" ]]; then
  echo "WARNING: --jobs $JOBS 过大，EBI 会拒绝过多并发连接（Could not connect）；已降为 $JOBS_MAX。" >&2
  JOBS="$JOBS_MAX"
fi

DOWNLOADER="${MIRNA_DOWNLOADER:-wget}"
case "$DOWNLOADER" in
  wget)
    if ! command -v wget >/dev/null 2>&1; then
      echo "ERROR: 未找到 wget。请先安装（如 yum install wget / apt install wget / micromamba install -c conda-forge wget），" >&2
      echo "       或临时设置 MIRNA_DOWNLOADER=curl 改用 curl。" >&2
      exit 1
    fi
    WGET_COMMON=(--continue --tries=5 --waitretry=5 --retry-connrefused --timeout=60 --read-timeout=120)
    # 老版 wget（<1.16）没有 --show-progress
    if wget --help 2>&1 | grep -q -- '--show-progress'; then
      WGET_BAR=(--quiet --show-progress --progress=bar:force:noscroll)
    else
      WGET_BAR=(--progress=bar:force)
    fi
    ;;
  curl)
    command -v curl >/dev/null 2>&1 || { echo "ERROR: MIRNA_DOWNLOADER=curl 但未找到 curl" >&2; exit 1; }
    ;;
  *) echo "ERROR: MIRNA_DOWNLOADER 只能是 wget 或 curl（收到：$DOWNLOADER）" >&2; exit 2 ;;
esac
export DOWNLOADER

MIRBASE_DIR="$DEST/mirbase/$MIRBASE_VERSION"
RFAM_DIR="$DEST/rfam/15.1"
CACHE="$RFAM_DIR/.rfam15_1_cache"
SELECTED_SRC="$PROJECT_ROOT/modules/04_discovery/mirdp2/inputs/rfam15_1_selected_families.tsv"
FAMILY_SHA_EXPECTED="5662343d24b6f8dab566977fabebeb9df4bbec47fb8991400749fc642f03df69"
RFAM_FASTA_BASE="${RFAM_FASTA_BASE:-https://ftp.ebi.ac.uk/pub/databases/Rfam/15.1/fasta_files}"
FAMILY_URL="${FAMILY_URL:-https://ftp.ebi.ac.uk/pub/databases/Rfam/15.1/database_files/family.txt.gz}"

# 23.1 / CURRENT：官方 mature.fa；22.1：version_files 钉死路径（可选回退）
if [[ "$MIRBASE_VERSION" == "23.1" || "$MIRBASE_VERSION" == "CURRENT" ]]; then
  MIRBASE_MATURE_URL="https://www.mirbase.org/download/mature.fa"
  MIRBASE_VERSION="23.1"
elif [[ "$MIRBASE_VERSION" == "22.1" ]]; then
  MIRBASE_MATURE_URL="https://www.mirbase.org/download_version_files/22.1/mature.fa"
else
  MIRBASE_MATURE_URL="https://www.mirbase.org/download_version_files/${MIRBASE_VERSION}/mature.fa"
fi
MIRBASE_DIR="$DEST/mirbase/$MIRBASE_VERSION"

ORGANISMS_URLS=(
  "https://www.mirbase.org/download/organisms.txt.gz"
  "https://www.mirbase.org/download/organisms.txt"
  "https://www.mirbase.org/download/CURRENT/organisms.txt.gz"
  "https://www.mirbase.org/download_version_files/${MIRBASE_VERSION}/organisms.txt.gz"
  "https://www.mirbase.org/download_version_files/22.1/organisms.txt.gz"
  "https://web.archive.org/web/20210526065824id_/ftp://mirbase.org/pub/mirbase/22.1/organisms.txt.gz"
)

# 单个文件下载（显示进度条）：写 .partial，成功后再 mv
fetch_get() {
  local url="$1" out="$2"
  if [[ "$DOWNLOADER" == wget ]]; then
    rm -f "$out.partial"
    if ! wget "${WGET_COMMON[@]}" "${WGET_BAR[@]}" -O "$out.partial" "$url"; then
      rm -f "$out.partial"; return 1
    fi
  else
    # shellcheck disable=SC2086
    curl --http1.1 --tlsv1.2 --fail --location --retry 4 --retry-delay 2 \
      --connect-timeout 45 --max-time 900 --progress-bar \
      ${CURL_OPTS:-} -o "$out.partial" "$url" || { rm -f "$out.partial"; return 1; }
  fi
  [[ -s "$out.partial" ]] || { rm -f "$out.partial"; return 1; }
  mv "$out.partial" "$out"
}

write_provenance() {
  local path="$1"; shift
  {
    echo "# reference provenance"
    echo "generated_utc=$(date -u +%Y-%m-%dT%H:%M:%SZ)"
    echo "host=$(hostname 2>/dev/null || echo unknown)"
    echo "project_root=$PROJECT_ROOT"
    echo "dest=$DEST"
    for line in "$@"; do echo "$line"; done
  } > "$path"
}

sync_shared() {
  local shared="${MIRNA_SHARED_ROOT:-$HOME/.local/share/plant-mirna}"
  mkdir -p "$shared/references"
  if [[ "$DO_MIRBASE" -eq 1 ]]; then
    mkdir -p "$shared/references/mirbase"
    rm -rf "$shared/references/mirbase/$MIRBASE_VERSION"
    cp -a "$MIRBASE_DIR" "$shared/references/mirbase/$MIRBASE_VERSION"
  fi
  if [[ "$DO_RFAM" -eq 1 ]]; then
    mkdir -p "$shared/references/rfam/15.1"
    for f in ncRNA_rfam15_1.fa.gz rfam15_1_family.txt.gz rfam15_1_selected_families.tsv \
             rfam15_1_downloads.sha256 SHA256SUMS PROVENANCE.txt; do
      [[ -e "$RFAM_DIR/$f" ]] || continue
      cp -a "$RFAM_DIR/$f" "$shared/references/rfam/15.1/$f"
    done
  fi
  echo "已同步到共享目录：$shared/references/"
  echo "请在 project.env 中设置："
  if [[ "$DO_RFAM" -eq 1 ]]; then
    echo "  MIRNA_RFAM_FASTA=\"$shared/references/rfam/15.1/ncRNA_rfam15_1.fa.gz\""
  fi
  if [[ "$DO_MIRBASE" -eq 1 ]]; then
    echo "  MIRNA_MIRBASE_MATURE=\"$shared/references/mirbase/$MIRBASE_VERSION/mature_viridiplantae.fa.gz\""
    echo "  MIRNA_MIRBASE_VERSION=\"$MIRBASE_VERSION\""
    echo "  MIRNA_MIRBASE_ORGANISMS=\"$shared/references/mirbase/$MIRBASE_VERSION/organisms.txt.gz\""
  fi
}

download_mirbase() {
  mkdir -p "$MIRBASE_DIR"
  local mature_fa="$MIRBASE_DIR/mature.fa"
  local mature_gz="$MIRBASE_DIR/mature.fa.gz"
  if [[ "$FORCE" -eq 1 || ! -s "$mature_gz" ]]; then
    echo "下载 miRBase $MIRBASE_VERSION mature.fa …"
    fetch_get "$MIRBASE_MATURE_URL" "$mature_fa"
    head -1 "$mature_fa" | grep -q '^>' || { echo "mature.fa 格式异常" >&2; exit 1; }
    grep -q 'MIMAT' "$mature_fa" || { echo "mature.fa 未发现 MIMAT 编号" >&2; exit 1; }
    gzip -nc "$mature_fa" > "$mature_gz.tmp"
    mv "$mature_gz.tmp" "$mature_gz"
  else
    echo "复用已有 $mature_gz"
    gzip -t "$mature_gz"
    [[ -s "$mature_fa" ]] || gzip -cd "$mature_gz" > "$mature_fa"
  fi

  local org="$MIRBASE_DIR/organisms.txt.gz"
  # 代码树自带的 organisms（references/mirbase/<版本>/，附 .sha256）优先：官方地址常 500、archive.org 常超时；
  # 该表只是物种前缀 → 分类，版本内固定。校验通过才用；没有自带副本的版本才联网下载。
  local bundled="$PROJECT_ROOT/references/mirbase/$MIRBASE_VERSION/organisms.txt.gz"
  if [[ ! -s "$org" && -s "$bundled" && "$bundled" != "$org" ]] \
      && (cd "$(dirname "$bundled")" && sha256sum --quiet -c organisms.txt.gz.sha256); then
    echo "使用代码树自带的 miRBase $MIRBASE_VERSION organisms（SHA256 已核对）：$bundled"
    cp -p "$bundled" "$org"
  fi
  if [[ "$FORCE" -eq 1 || ! -s "$org" ]]; then
    local ok=0 tmp
    for url in "${ORGANISMS_URLS[@]}"; do
      echo "尝试 organisms：$url"
      tmp="$MIRBASE_DIR/.organisms.download"
      rm -f "$tmp" "$tmp.partial"
      if fetch_get "$url" "$tmp"; then
        if gzip -t "$tmp" 2>/dev/null; then
          mv "$tmp" "$org"; ok=1; break
        elif head -1 "$tmp" | grep -qE '^#organism|^aqu[[:space:]]|^cre[[:space:]]'; then
          gzip -nc "$tmp" > "$org.tmp" && mv "$org.tmp" "$org"
          rm -f "$tmp"; ok=1; break
        fi
      fi
      rm -f "$tmp" "$tmp.partial" "$org" "$org.tmp"
    done
    # 官方 CURRENT 常无 organisms：回退到同工程 22.1 表（物种前缀跨版本稳定）
    if [[ "$ok" -ne 1 ]]; then
      for fallback in "$DEST/mirbase/22.1/organisms.txt.gz" \
                      "$PROJECT_ROOT/references/mirbase/22.1/organisms.txt.gz"; do   # 自带 23.1 副本已在上面按 SHA256 处理
        if [[ -s "$fallback" ]] && gzip -t "$fallback"; then
          echo "WARNING: 官方 organisms 下载失败；使用本地副本 $fallback（Viridiplantae 前缀表）。" >&2
          cp -a "$fallback" "$org"
          ok=1
          break
        fi
      done
    fi
    if [[ "$ok" -ne 1 ]]; then
      echo "ERROR: 缺少 organisms.txt.gz。06b 默认只用 Viridiplantae，不能静默退回全物种。" >&2
      exit 1
    fi
  else
    echo "复用已有 $org"; gzip -t "$org"
  fi

  # 生成植物版 mature（Viridiplantae）
  local plant_fa="$MIRBASE_DIR/mature_viridiplantae.fa"
  local plant_gz="$MIRBASE_DIR/mature_viridiplantae.fa.gz"
  if [[ "$FORCE" -eq 1 || ! -s "$plant_gz" ]]; then
    echo "按 organisms Viridiplantae 过滤 mature → mature_viridiplantae.fa …"
    python3 - "$mature_fa" "$org" "$plant_fa" <<'PY'
import gzip, sys
from pathlib import Path
mature_fa, org_path, out_fa = map(Path, sys.argv[1:4])
opener = (lambda p: gzip.open(p, "rt")) if str(org_path).endswith(".gz") else open
prefs = set()
with opener(org_path) as fh:
    for line in fh:
        if not line.strip() or line.startswith("#"):
            continue
        cols = line.rstrip("\n").split("\t")
        if len(cols) >= 4 and "Viridiplantae" in cols[3]:
            prefs.add(cols[0])
if not prefs:
    sys.exit("organisms 中没有 Viridiplantae 前缀")
keep = False
header = None
seq = []
out = []
n_in = n_out = 0
with open(mature_fa) as fh:
    for line in fh:
        if line.startswith(">"):
            if keep and header is not None:
                out.append(header)
                out.append("".join(seq) + "\n")
                n_out += 1
            n_in += 1
            header = line
            name = line[1:].split()[0]
            keep = name.split("-")[0] in prefs
            seq = []
        elif keep:
            seq.append(line.strip())
if keep and header is not None:
    out.append(header)
    out.append("".join(seq) + "\n")
    n_out += 1
out_fa.write_text("".join(out))
print(f"mature {n_in} → Viridiplantae {n_out}（{len(prefs)} 个植物前缀定义）")
PY
    gzip -nc "$plant_fa" > "$plant_gz.tmp"
    mv "$plant_gz.tmp" "$plant_gz"
  else
    echo "复用已有 $plant_gz"
    gzip -t "$plant_gz"
    [[ -s "$plant_fa" ]] || gzip -cd "$plant_gz" > "$plant_fa"
  fi

  {
    echo "# miRBase $MIRBASE_VERSION"
    sha256sum "$mature_fa" "$mature_gz" "$plant_fa" "$plant_gz" "$org"
  } > "$MIRBASE_DIR/SHA256SUMS"

  write_provenance "$MIRBASE_DIR/PROVENANCE.txt" \
    "resource=miRBase" \
    "version=$MIRBASE_VERSION" \
    "mature_url=$MIRBASE_MATURE_URL" \
    "mature_records=$(grep -c '^>' "$mature_fa")" \
    "mature_viridiplantae_records=$(grep -c '^>' "$plant_fa")" \
    "mature_sha256=$(sha256sum "$mature_fa" | awk '{print $1}')" \
    "mature_gz_sha256=$(sha256sum "$mature_gz" | awk '{print $1}')" \
    "mature_viridiplantae_sha256=$(sha256sum "$plant_fa" | awk '{print $1}')" \
    "organisms=required for Viridiplantae filter; official CURRENT may 404 — local 22.1 table fallback OK"

  echo "miRBase 完成：$mature_gz ；植物版：$plant_gz"
}


# 递归结束某进程及其全部子进程（xargs → bash worker → wget）
kill_tree() {
  local pid="$1" child
  for child in $(ps -o pid= --ppid "$pid" 2>/dev/null); do kill_tree "$child"; done
  kill "$pid" 2>/dev/null || true
}

# 844 家族并行阶段的总进度条：workers 追加状态文件，本函数原地刷新一行
progress_monitor() {
  local status="$1" total="$2" xpid="$3" retry_log="$4"
  local start; start=$(date +%s)
  local tty=0; [[ -t 1 ]] && tty=1
  local last_pct=-1 last_t=0
  while :; do
    local alive=0; kill -0 "$xpid" 2>/dev/null && alive=1
    local stats; stats=$(awk '{n++; b+=$2; if($1=="fail")f++; if($1=="cached")c++} END{printf "%d %d %d %d", n, b, f, c}' "$status" 2>/dev/null)
    local n bytes fails cached
    read -r n bytes fails cached <<<"${stats:-0 0 0 0}"
    local pct=$(( total > 0 ? n * 100 / total : 100 ))
    local el=$(( $(date +%s) - start ))
    local new=$(( n - cached ))
    local eta="--:--"
    if [[ $new -gt 0 && $n -lt $total ]]; then
      local r=$(( el * (total - n) / new ))
      eta=$(printf '%02d:%02d' $((r/60)) $((r%60)))
    elif [[ $n -ge $total ]]; then eta="00:00"; fi
    local w=30 fill=$(( pct * 30 / 100 ))
    local bar; bar="$(printf '%*s' "$fill" '' | tr ' ' '#')$(printf '%*s' $((w-fill)) '' | tr ' ' '-')"
    local mb; mb=$(awk -v b="$bytes" 'BEGIN{printf "%.1f", b/1048576}')
    local nr=0; [[ -s "$retry_log" ]] && nr=$(wc -l < "$retry_log")
    local line
    line=$(printf '[%s] %d/%d (%d%%) 已下 %s MB 复用 %d 失败 %d 重试 %d 用时 %02d:%02d 预计剩余 %s' \
      "$bar" "$n" "$total" "$pct" "$mb" "$cached" "$fails" "$nr" $((el/60)) $((el%60)) "$eta")
    if [[ $tty -eq 1 ]]; then
      printf '\r\033[K%s' "$line"
    elif [[ $alive -eq 0 || $pct -ge $((last_pct + 5)) || $((el - last_t)) -ge 30 ]]; then
      echo "$line"; last_pct=$pct; last_t=$el
    fi
    if [[ $alive -eq 0 ]]; then
      [[ $tty -eq 1 ]] && echo
      break
    fi
    sleep 1
  done
}

build_rfam() {
  mkdir -p "$RFAM_DIR" "$CACHE"
  [[ -f "$SELECTED_SRC" ]] || { echo "缺少入选家族表：$SELECTED_SRC" >&2; exit 1; }
  cp -a "$SELECTED_SRC" "$RFAM_DIR/rfam15_1_selected_families.tsv"
  local n_sel; n_sel="$(wc -l < "$RFAM_DIR/rfam15_1_selected_families.tsv")"
  [[ "$n_sel" -eq 844 ]] || { echo "入选家族数不是 844（实际 $n_sel）" >&2; exit 1; }

  local family_gz="$RFAM_DIR/rfam15_1_family.txt.gz"
  if [[ "$FORCE" -eq 1 || ! -s "$family_gz" ]]; then
    echo "下载 Rfam 15.1 family.txt.gz …"
    fetch_get "$FAMILY_URL" "$family_gz"
  fi
  printf '%s  %s\n' "$FAMILY_SHA_EXPECTED" "$family_gz" | sha256sum -c -

  echo "下载 / 复用 844 个 Rfam 家族 FASTA（并行 $JOBS）…"
  local fail_list="$RFAM_DIR/rfam15_1_download_failures.txt"
  : > "$fail_list"
  local status="$RFAM_DIR/.download_status"
  : > "$status"
  download_one() {
    local family="$1"
    local file="$CACHE/$family.fa.gz"
    local st="${STATUS_FILE:-/dev/null}"
    if [[ "${FORCE:-0}" != 1 ]] && gzip -t "$file" 2>/dev/null; then
      echo "cached $(stat -c %s "$file" 2>/dev/null || echo 0) $family" >> "$st"; return 0
    fi
    [[ "${FORCE:-0}" == 1 ]] && rm -f "$file.partial"
    local attempt=1 ok
    while [[ $attempt -le 15 ]]; do
      ok=0
      if [[ "$DOWNLOADER" == wget ]]; then
        # --continue 续传上次中断的 .partial；完整性由 gzip -t 把关
        wget --quiet --continue --tries=2 --waitretry=3 --retry-connrefused \
          --timeout=60 --read-timeout=120 -O "$file.partial" \
          "$RFAM_FASTA_BASE/$family.fa.gz" && ok=1
      else
        curl --http1.1 --tlsv1.2 --fail --location --silent --show-error --retry 2 --retry-delay 3 \
          --connect-timeout 60 --max-time 1800 -C - -o "$file.partial" \
          "$RFAM_FASTA_BASE/$family.fa.gz" && ok=1
      fi
      if [[ $ok -eq 1 ]] && gzip -t "$file.partial" 2>/dev/null; then
        mv "$file.partial" "$file"
        echo "ok $(stat -c %s "$file" 2>/dev/null || echo 0) $family" >> "$st"
        return 0
      fi
      # 下载“成功”但 gzip 损坏：丢弃 .partial 从头再来；网络失败则保留续传
      [[ $ok -eq 1 ]] && rm -f "$file.partial"
      echo "retry $attempt for $family" >> "${RETRY_LOG:-/dev/stderr}"
      sleep $(( attempt < 8 ? attempt + 1 : 15 ))
      attempt=$((attempt + 1))
    done
    echo "$family" >> "$fail_list"
    echo "fail 0 $family" >> "$st"
    return 1
  }
  export -f download_one
  local retry_log="$RFAM_DIR/rfam15_1_download_retries.log"
  : > "$retry_log"
  export CACHE FORCE RFAM_FASTA_BASE fail_list DOWNLOADER
  export STATUS_FILE="$status" RETRY_LOG="$retry_log"

  local total; total="$(wc -l < "$RFAM_DIR/rfam15_1_selected_families.tsv")"
  set +e
  cut -f1 "$RFAM_DIR/rfam15_1_selected_families.tsv" \
    | xargs -P "$JOBS" -I{} bash -c 'download_one "$@"' _ {} &
  local xpid=$!
  progress_monitor "$status" "$total" "$xpid" "$retry_log" &
  local mpid=$!
  trap 'echo; echo "中断：停止下载（已完成的文件会保留，可直接重跑续传）" >&2; kill_tree "$xpid"; kill_tree "$mpid"; exit 130' INT TERM
  wait "$xpid"
  wait "$mpid"
  trap - INT TERM
  rm -f "$status"
  if [[ -s "$retry_log" ]]; then
    echo "提示：共 $(wc -l < "$retry_log") 次重试，详见 $retry_log" >&2
  fi
  set -e
  if [[ -s "$fail_list" ]]; then
    echo "仍有 $(wc -l < "$fail_list") 个家族失败；串行重试…" >&2
    while read -r family; do [[ -n "$family" ]] || continue; download_one "$family" || true; done < "$fail_list"
    : > "$fail_list.tmp"
    while IFS=$'\t' read -r family _; do
      gzip -t "$CACHE/$family.fa.gz" 2>/dev/null || echo "$family" >> "$fail_list.tmp"
    done < "$RFAM_DIR/rfam15_1_selected_families.tsv"
    mv "$fail_list.tmp" "$fail_list"
    if [[ -s "$fail_list" ]]; then
      echo "下载仍失败：$fail_list；请稍后重跑（复用已成功文件）。" >&2
      exit 1
    fi
  fi

  local manifest="$RFAM_DIR/rfam15_1_downloads.sha256"
  : > "$manifest.tmp"
  while IFS=$'\t' read -r family _; do
    gzip -t "$CACHE/$family.fa.gz"
    sha256sum "$CACHE/$family.fa.gz" >> "$manifest.tmp"
  done < "$RFAM_DIR/rfam15_1_selected_families.tsv"
  mv "$manifest.tmp" "$manifest"

  local out_fa="$RFAM_DIR/ncRNA_rfam15_1.fa.gz"
  if [[ "$FORCE" -ne 1 && -s "$out_fa" ]]; then
    # 旧版匿名头或已是家族头都可跳过；要刷新家族头请加 --force
    echo "已有排除库，跳过合并：$out_fa（需要重建请加 --force）"
  else
    echo "合并去重生成 ncRNA_rfam15_1.fa.gz（保留 RF#####;name 头，可能需数分钟）…"
    python3 "$PROJECT_ROOT/scripts/merge_rfam_exclusion_fa.py" \
      --selected "$RFAM_DIR/rfam15_1_selected_families.tsv" \
      --family-txt "$family_gz" \
      --cache-dir "$CACHE" \
      --output "$out_fa"
  fi
  gzip -t "$out_fa"

  {
    echo "# Rfam 15.1 curated ncRNA exclusion set"
    sha256sum "$out_fa" "$family_gz" "$RFAM_DIR/rfam15_1_selected_families.tsv"
  } > "$RFAM_DIR/SHA256SUMS"

  write_provenance "$RFAM_DIR/PROVENANCE.txt" \
    "resource=Rfam" \
    "version=15.1" \
    "note=Rfam CURRENT on ftp.ebi.ac.uk is 15.1 (latest as of 2026-11)" \
    "scope=Gene; rRNA|tRNA|snRNA|ribozyme (exclude miRNA); 844 families" \
    "family_url=$FAMILY_URL" \
    "family_sha256=$FAMILY_SHA_EXPECTED" \
    "fasta_base=$RFAM_FASTA_BASE" \
    "output=$out_fa" \
    "output_sha256=$(sha256sum "$out_fa" | awk '{print $1}')" \
    "n_records=$(gzip -cd "$out_fa" | awk 'BEGIN{c=0} /^>/{c++} END{print c}')"

  local packaged="$PROJECT_ROOT/modules/04_discovery/mirdp2/inputs/ncRNA_rfam15_1.fa.gz"
  if [[ ! -e "$packaged" ]]; then
    cp -a "$out_fa" "$packaged"
    echo "已复制到 mirdp2 inputs：$packaged"
  fi
  echo "Rfam 完成：$out_fa"
}

echo "工程根：$PROJECT_ROOT"
echo "参考根：$DEST"
[[ "$DO_MIRBASE" -eq 1 ]] && download_mirbase
[[ "$DO_RFAM" -eq 1 ]] && build_rfam
[[ "$INSTALL_SHARED" -eq 1 ]] && sync_shared

cat <<EOF

完成。建议在 config/project.env 写入：
  MIRNA_RFAM_FASTA="$DEST/rfam/15.1/ncRNA_rfam15_1.fa.gz"
  MIRNA_MIRBASE_MATURE="$DEST/mirbase/$MIRBASE_VERSION/mature_viridiplantae.fa.gz"
  MIRNA_MIRBASE_VERSION="$MIRBASE_VERSION"
  MIRNA_MIRBASE_ORGANISMS="$DEST/mirbase/$MIRBASE_VERSION/organisms.txt.gz"
若已 --install-shared，优先指向 \$MIRNA_SHARED_ROOT/references/...
历史对照可用：bash scripts/download_references.sh --mirbase-version 22.1 --mirbase-only
EOF
