#!/usr/bin/env bash
# 目的：重做 Rfam 15.1 的“四类 RNA 排除库”，不是下载或排除整个 Rfam。
# 只选 rRNA、tRNA、snRNA（含 snoRNA）、ribozyme；不选 miRNA。
# 输入：官方 family.txt.gz，以及联网下载的入选家族 FASTA。
# 输出：入选家族表、下载缓存、每个下载文件的 SHA-256、合并去重的 FASTA。
# 现成 FASTA 已交付；服务器正常分析只运行 02b，不必重跑本制作脚本。
set -euo pipefail

cd "$(dirname "$0")/../../.."
OUT=modules/04_discovery/mirdp2/inputs
CACHE="$OUT/.rfam15_1_cache"
BASE=https://ftp.ebi.ac.uk/pub/databases/Rfam/15.1/fasta_files
MANIFEST="$OUT/rfam15_1_downloads.sha256"
mkdir -p "$CACHE"

# 第 19 列是家族类型；只保留四类非 miRNA 家族，且第 16 列有序列。
printf '5662343d24b6f8dab566977fabebeb9df4bbec47fb8991400749fc642f03df69  %s\n' \
  "$OUT/rfam15_1_family.txt.gz" | sha256sum -c -
gzip -cd "$OUT/rfam15_1_family.txt.gz" |
  awk -F '\t' '$19 ~ /^Gene; (rRNA|tRNA|snRNA|ribozyme);/ && $16 > 0 {print $1 "\t" $16 "\t" $19}' \
  > "$OUT/rfam15_1_selected_families.tsv"
test "$(wc -l < "$OUT/rfam15_1_selected_families.tsv")" -eq 844 || {
  echo "入选家族数不是预期的 844；停止制作。" >&2
  exit 1
}

# 按 RF 编号下载入选家族的 FASTA；已存在且 gzip 完整的文件直接复用。
cut -f1 "$OUT/rfam15_1_selected_families.tsv" |
  xargs -P 6 -I{} bash -c '
    file="$1/{}.fa.gz"
    gzip -t "$file" 2>/dev/null && exit 0
    curl --fail --location --silent --show-error --retry 4 --retry-delay 2 \
      --connect-timeout 25 --max-time 900 -C - -o "$file" "$2/{}.fa.gz"
    gzip -t "$file"
  ' _ "$CACHE" "$BASE"

# 下载结束后再次检查全部 844 个 gzip，并记录实际用于合并的源文件校验值。
# 以后保留缓存时，可在项目根目录运行 sha256sum -c "$MANIFEST" 逐一核对。
# 此记录不是官方校验码；如果删除缓存，就无法据此复核每个原始下载文件。
: > "$MANIFEST.tmp"
while IFS=$'\t' read -r family _; do
  gzip -t "$CACHE/$family.fa.gz"
  sha256sum "$CACHE/$family.fa.gz" >> "$MANIFEST.tmp"
done < "$OUT/rfam15_1_selected_families.tsv"
mv "$MANIFEST.tmp" "$MANIFEST"

# 合并序列，统一 U/T 和模糊字符，完全相同序列去重；头保留 RF#####;name（多家族逗号连接）。
# 03b 用整条成熟序列精确匹配，并据此回写命中家族。
ROOT="$(cd "$(dirname "$0")/../../.." && pwd)"
python3 "$ROOT/scripts/merge_rfam_exclusion_fa.py" \
  --selected "$OUT/rfam15_1_selected_families.tsv" \
  --family-txt "$OUT/rfam15_1_family.txt.gz" \
  --cache-dir "$CACHE" \
  --output "$OUT/ncRNA_rfam15_1.fa.gz"

echo "Rfam 15.1 四类 RNA 排除库已生成：$OUT/ncRNA_rfam15_1.fa.gz"
