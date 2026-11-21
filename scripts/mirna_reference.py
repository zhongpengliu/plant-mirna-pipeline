#!/usr/bin/env python3
"""已知植物 miRNA 参考库（miRBase / PmiREN）的唯一读取与同源判定入口；06b 与 09 共用，只读、不联网。

库的选择在 config.yaml 的 homology 段（scripts/pipeline_config.py 校验）；miRBase 路径在 project.env（MIRNA_MIRBASE_*）；
PmiREN 由 06b 的 setup.sh（lib/install_references.sh）下载并整理到 $MIRNA_SHARED_ROOT/references/pmiren/<version>/。

同源判定（与 BLASTN-short 无缺口比对等价，不需 BLAST）：
  identical         成熟序列与参考成熟序列完全相同（U→T）
  family_conserved  无缺口，偏移 -2..+2 nt，错配 ≤2 且 错配+悬垂 ≤3
  novel_candidate   两者皆非
多库时各库分别判定，取最好的一类；同等时按 homology.databases 的顺序取命中名。

命令行：
  python3 scripts/mirna_reference.py check                         # 核对所选参考库是否就绪
  python3 scripts/mirna_reference.py annotate --fasta F --out O    # 逐条成熟序列注释（09）
"""
import argparse
import csv
import gzip
import hashlib
import os
from pathlib import Path
import re
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
from pipeline_config import homology_settings, load_checked  # noqa: E402

MAX_MISMATCH, MAX_EDIT, MAX_SHIFT = 2, 3, 2
SEED = 5   # ≥18 nt 的查询在上述阈值下必有一段 ≥5 nt 的完全匹配（3 段鸽巢），据此预筛候选，结果与全量比对相同
CLASSES = ("identical", "family_conserved", "novel_candidate")
# PmiREN 发布表：版本 → 下载地址（依次尝试）与官方 SHA256。新版本在此登记一行即可。
PMIREN_RELEASES = {
    "3.1": {"date": "2026-09-28", "size": 734903016,
            "sha256": "69c232e898a3b140877540cb06773123cefc9157486551b6415e0bd63cfc02d9",
            "urls": ("https://github.com/yanlREN/mirna-expert-distillation/releases/download/"
                     "pmiren3.1-data-20260928/FTP_download.tar.gz",
                     "https://zenodo.org/api/records/23050338/files/FTP_download.tar.gz/content")},
}
SETUP_HINT = "在可联网的登录节点运行 bash modules/06b_annotate_homology/setup.sh"


def opener(path):
    return gzip.open(path, "rt") if str(path).endswith(".gz") else open(path)


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def dna(seq):
    return seq.strip().upper().replace("U", "T")


def family_of(name):
    """ath-miR156a / Aof-miR156a-3p → miR156（无家族字段时的回退）。"""
    core = name.split("-", 1)[1] if "-" in name else name
    m = re.match(r"(miR|MIR|let-7|lin-4)N?(\d+)", core)
    return (m.group(1) + m.group(2)) if m else core


def family_key(family):
    """跨库统一的家族键：miR156 / MIR156 → MIR156；其他名称（如 PmiREN 的 Lch-MIRN8001）原样大写。"""
    m = re.fullmatch(r"MIR(\d+)", family.upper())
    return f"MIR{m.group(1)}" if m else family.upper()


def compare(query, ref):
    best = None
    for shift in range(-MAX_SHIFT, MAX_SHIFT + 1):
        mism = overlap = 0
        for i, base in enumerate(query):
            j = i + shift
            if 0 <= j < len(ref):
                overlap += 1
                mism += base != ref[j]
        score = (mism + (len(query) - overlap) + (len(ref) - overlap), mism)
        if best is None or score < best:
            best = score
    return best


class Reference:
    """一个参考库：records 为 (名称, 序列, 家族, 物种)，顺序即同等命中时的优先级。"""

    def __init__(self, db, version, records, meta, warnings=()):
        if not records:
            raise ValueError(f"{db} 中没有可用序列")
        self.db, self.version, self.records, self.meta, self.warnings = db, version, records, meta, list(warnings)
        self.exact, self.seqs, self.index = {}, [], {}
        for rec in records:
            if rec[1] not in self.exact:
                self.exact[rec[1]] = rec
                self.seqs.append(rec)
        for n, rec in enumerate(self.seqs):
            for i in range(len(rec[1]) - SEED + 1):
                self.index.setdefault(rec[1][i:i + SEED], set()).add(n)

    def classify(self, seq):
        """→ (类别, 命中名, 家族, edit)；未命中时名称与家族为空。"""
        if seq in self.exact:
            rec = self.exact[seq]
            return "identical", rec[0], rec[2], 0
        if len(seq) >= 18:
            cand = sorted(set().union(*(self.index.get(seq[i:i + SEED], ()) for i in range(len(seq) - SEED + 1))))
        else:
            cand = range(len(self.seqs))
        best = None
        for n in cand:
            rec = self.seqs[n]
            if abs(len(rec[1]) - len(seq)) > MAX_SHIFT * 2:
                continue
            edit, mism = compare(seq, rec[1])
            if mism <= MAX_MISMATCH and edit <= MAX_EDIT and (best is None or (edit, mism, n) < best[0]):
                best = ((edit, mism, n), rec)
        if best:
            return "family_conserved", best[1][0], best[1][2], best[0][0]
        return "novel_candidate", "", "", ""


# ---------------- miRBase（路径与物种过滤在 project.env） ----------------
def _organism_rows(path):
    with opener(path) as handle:
        return [c for c in (line.rstrip("\n").split("\t") for line in handle
                            if line.strip() and not line.startswith("#")) if len(c) >= 4]


def load_mirbase(env):
    mature = env.get("MIRNA_MIRBASE_MATURE", "")
    version = env.get("MIRNA_MIRBASE_VERSION", "UNKNOWN")
    taxon = (env.get("MIRNA_MIRBASE_TAXON") or "Viridiplantae").strip()
    if not mature or not Path(mature).is_file():
        raise ValueError(f"缺少固定版本 miRBase mature.fa（{mature or '未配置 MIRNA_MIRBASE_MATURE'}）；{SETUP_HINT}"
                         "（或 bash scripts/download_references.sh --mirbase-only），并在 project.env 设 MIRNA_MIRBASE_MATURE")
    candidates = [Path(p) for p in (env.get("MIRNA_MIRBASE_ORGANISMS"),) if p]
    candidates += [Path(mature).resolve().parent / f for f in ("organisms.txt.gz", "organisms.txt")]
    org = next((p for p in candidates if p.is_file()), None)
    if org is None:
        raise ValueError("缺少 miRBase organisms.txt(.gz)（默认只用 Viridiplantae，不静默用全物种）；"
                         f"{SETUP_HINT}，或在 project.env 设 MIRNA_MIRBASE_ORGANISMS")
    rows = _organism_rows(org)
    plants = {c[0] for c in rows if "Viridiplantae" in c[3]}
    keep = {c[0] for c in rows} if taxon == "all" else {c[0] for c in rows if taxon in c[3]}
    if not keep:
        raise ValueError(f"organisms 中没有 tree 列含 {taxon} 的物种前缀：{org}")
    warnings = []
    if taxon == "all":
        nonplant = sorted(keep - plants)
        warnings.append(f"WARNING: MIRNA_MIRBASE_TAXON=all，含非植物前缀 {len(nonplant)} 个"
                        f"（例如 {', '.join(nonplant[:8])}…）；结果可能把动物同源抬进 Tier1。")
    records, name = [], None
    with opener(mature) as handle:
        for line in handle:
            if line.startswith(">"):
                name = line[1:].split()[0]
            elif name:
                if name.split("-")[0] in keep:
                    records.append((name, dna(line), family_of(name), name.split("-")[0]))
                name = None
    used = sorted({r[3] for r in records})
    nonplant_loaded = [s for s in used if s not in plants]
    if nonplant_loaded and taxon != "all":
        warnings.append(f"WARNING: 载入 mature 仍含非 Viridiplantae 前缀：{', '.join(nonplant_loaded[:12])}")
    meta = [("mirbase_mature", mature), ("mirbase_version", version), ("mirbase_sha256", sha256(mature)),
            ("mirbase_records_used", len(records)), ("mirbase_organisms", org), ("mirbase_taxon_filter", taxon),
            ("mirbase_species_used", len(used))]
    return Reference("mirbase", version, records, meta, warnings)


# ---------------- PmiREN（06b setup 整理后的目录） ----------------
def pmiren_dir(env, version):
    shared = env.get("MIRNA_SHARED_ROOT") or os.path.expanduser("~/.local/share/plant-mirna")
    return Path(shared) / "references/pmiren" / version


def parse_header(line):
    name, *fields = line[1:].split()
    info = dict(f.split("=", 1) for f in fields if "=" in f)
    return name, info.get("family", ""), info.get("species", "")


def load_pmiren(settings, env):
    version = settings["pmiren_version"]
    base = pmiren_dir(env, version)
    mature = base / "mature.fa.gz"
    if not (base / "release.tsv").is_file() or not mature.is_file():
        raise ValueError(f"缺少 PmiREN {version}（{base}）；{SETUP_HINT}")
    available = [row["species"] for row in csv.DictReader((base / "species.tsv").open(), delimiter="\t")]
    wanted = available if settings["pmiren_species"] == "all" else settings["pmiren_species"]
    unknown = sorted(set(wanted) - set(available)) + sorted(set(settings["pmiren_prefer"]) - set(available))
    if unknown:
        raise ValueError(f"PmiREN {version} 中没有物种：{', '.join(unknown)}（可用名称见 {base / 'species.tsv'}）")
    keep = set(wanted) - set(settings["pmiren_exclude"])
    rank = {sp: i for i, sp in enumerate(settings["pmiren_prefer"])}
    records, name = [], None
    with opener(mature) as handle:
        for line in handle:
            if line.startswith(">"):
                name, fam, sp = parse_header(line)
            elif name:
                if sp in keep:
                    records.append((name, dna(line), fam or family_of(name), sp))
                name = None
    records.sort(key=lambda r: rank.get(r[3], len(rank)))   # 稳定排序：偏好物种在前，其余保持原顺序
    release = dict(line.rstrip("\n").split("\t", 1) for line in (base / "release.tsv").open() if "\t" in line)
    meta = [("pmiren_version", version), ("pmiren_dir", base), ("pmiren_archive_sha256", release.get("archive_sha256", "")),
            ("pmiren_mature_sha256", sha256(mature)), ("pmiren_records_used", len(records)),
            ("pmiren_species_used", len({r[3] for r in records})), ("pmiren_species_available", len(available)),
            ("pmiren_excluded", ",".join(settings["pmiren_exclude"])), ("pmiren_prefer", ",".join(settings["pmiren_prefer"]))]
    ref = Reference("pmiren", version, records, meta)
    ref.family_targets = {row["family"]: row for row in
                          csv.DictReader((base / "family_targets.tsv").open(), delimiter="\t")}
    return ref


def load(root=ROOT, env=None, config=None):
    """按 homology.databases 载入参考库（顺序即优先级）。"""
    env = os.environ if env is None else env
    settings = homology_settings(load_checked(Path(root) / "config/config.yaml") if config is None else config)
    return [load_mirbase(env) if db == "mirbase" else load_pmiren(settings, env) for db in settings["databases"]]


ANNOT_FIELDS = ("homology_class", "best_hit_db", "best_hit", "hit_family", "edit_distance")


def annotate(seq, refs):
    """多库判定：各库的类别 + 最好的命中；PmiREN 在场时附该家族在 PmiREN 中的靶基因证据（物种数）。"""
    seq = dna(seq)
    per = [(ref, ref.classify(seq)) for ref in refs]
    ref, (klass, hit, fam, edit) = min(per, key=lambda x: CLASSES.index(x[1][0]))
    out = dict(homology_class=klass, best_hit_db=ref.db if hit else "", best_hit=hit, hit_family=fam, edit_distance=edit)
    out.update({f"{r.db}_class": c[0] for r, c in per})
    for r, _ in per:
        if r.db == "pmiren":
            row = r.family_targets.get(family_key(fam), {}) if fam else {}
            out["pmiren_family_target_species"] = row.get("target_species", "")
            out["pmiren_family_degradome_species"] = row.get("degradome_species", "")
    return out


def summary_lines(refs):
    lines = [f"{k}\t{v}" for ref in refs for k, v in ref.meta]
    lines.append(f"rule\tidentical=exact; family_conserved=ungapped shift<=±{MAX_SHIFT}, mismatch<={MAX_MISMATCH}, "
                 f"edit<={MAX_EDIT}; databases={','.join(r.db for r in refs)} (best class, ties by order)")
    return lines + [w for ref in refs for w in ref.warnings]


def read_fasta(path):
    records, name = [], None
    with opener(path) as handle:
        for line in handle:
            if line.startswith(">"):
                name = line[1:].split()[0]
            elif name and line.strip():
                records.append((name, line.strip()))
                name = None
    return records


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("command", choices=("check", "annotate"))
    parser.add_argument("--fasta", type=Path)
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()
    try:
        refs = load()
        if args.command == "check":
            print("\n".join(summary_lines(refs)))
            return
        if not args.fasta or not args.out:
            parser.error("annotate 需要 --fasta 与 --out")
        rows = [dict(id=name, sequence=dna(seq), **annotate(seq, refs)) for name, seq in read_fasta(args.fasta)]
        fields = ["id", "sequence", *ANNOT_FIELDS, *(f"{r.db}_class" for r in refs)]
        if any(r.db == "pmiren" for r in refs):
            fields += ["pmiren_family_target_species", "pmiren_family_degradome_species"]
        args.out.parent.mkdir(parents=True, exist_ok=True)
        with args.out.open("w", newline="") as handle:
            w = csv.DictWriter(handle, fields, delimiter="\t", lineterminator="\n")
            w.writeheader()
            w.writerows(rows)
        args.out.with_suffix(".summary.txt").write_text("\n".join(summary_lines(refs)) + "\n")
        counts = {k: sum(r["homology_class"] == k for r in rows) for k in CLASSES}
        print(f"已知 miRNA 注释：{len(rows)} 条 → {args.out}；" + "，".join(f"{k} {v}" for k, v in counts.items()))
    except (OSError, ValueError, KeyError) as error:
        sys.exit(f"参考库错误：{error}")


if __name__ == "__main__":
    main()
