#!/usr/bin/env bash
#SBATCH --job-name=m04_p2
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=40G
#SBATCH --time=05:00:00
#SBATCH --output=logs/p2.%A_%a.log
set -euo pipefail
# 固定本任务的排序环境。保留原版 sort +3 -25，防止相同前体被拆成多段。
export LC_ALL=C LANG=C
# 每个数组任务只处理一个文库。核对 mirdp2/<样本>/*_trimmed/ 下的植物候选表。
root=$PWD
read -r sample group clean < <(awk -v n="$SLURM_ARRAY_TASK_ID" 'NR==n+1 && n>0' inputs/samples.tsv)
stem=${sample}_trimmed
out=$root/mirdp2/$sample
mkdir -p mirdp2
mkdir "$out"
cd "$out"
# 在独立副本修正旧版同样的 FASTQ 路径、线程和空前体问题，不改 Pixi 安装。
engine=miRDP2-v1.1.4_pipeline.bash
bin=$root/.pixi/envs/mirna-mirdp2/bin
patch -s -F 0 -o "$engine" "$bin/$engine" "$root/compat/miRDP2.patch"
cp -R "$bin/scripts" .
cp "$root/compat/check_signatures.awk" scripts/
# 只在位置或丰度完全并列时按原 read ID 排序，避免由 Perl 哈希顺序决定。
patch -s -F 0 --forward scripts/mod-miRDP.pl "$root/compat/miRDP2_order.patch"
rfam=$("$root/.pixi/envs/mirna-core/bin/python" -B -c \
    'import tomllib; from pathlib import Path
p = Path("../../resources.toml").resolve()
print((p.parent / tomllib.loads(p.read_text())["rfam_index"]).resolve())')
for part in 1 2 3 4 rev.1 rev.2; do
    test -s "$rfam.$part.ebwt"
    ln -s "$rfam.$part.ebwt" "scripts/index/rfam_index.$part.ebwt"
done
index=$root/inputs/genome.fa
large=()
if [[ -f "$index.1.ebwtl" ]]; then large=(--large-index); fi
# 16 核。保留作者默认的 15 个位点上限、零错配、10 RPM 及最长 300 nt。
pixi run --manifest-path "$root/pixi.toml" --as-is -e mirna-mirdp2 \
    bash -ec 'cd "$1"; shift; exec bash -e "$@"' _ "$out" "$out/$engine" \
    -g "$index" -x "$index" -q -o "$out" -p 16 "${large[@]}" -i "$root/inputs/reads/$stem.fq"
grep -Fxq 'end...' "$stem/progress_log"
test "$(<"$stem/$stem.total_reads")" = "$clean"
awk -F '\t' 'NF != 8 {exit 1} END {print "predictions",NR}' "$stem/${stem}_filter_P_prediction"
