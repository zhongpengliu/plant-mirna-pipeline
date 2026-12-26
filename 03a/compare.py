"""02 逐个 ID 比较完整转录本和 CDS，结果见 02_compare/。"""
from collections import Counter
import csv
from itertools import combinations
from pathlib import Path
import subprocess
import tomllib
from typing import NamedTuple
from models import Transcript, read_models, splice, translate


def fasta(path):
    data = {}
    with open(path, "rb") as stream:
        name, pieces = None, []
        for line in stream:
            if line.startswith(b">"):
                if name is not None:
                    data[name] = b"".join(pieces)
                name = line[1:].split()[0].decode()
                if name in data:
                    raise ValueError(f"重复 FASTA ID {name}")
                pieces = []
            else:
                pieces.append(line.strip().upper())
        if name is None:
            raise ValueError(f"空 FASTA {path}")
        data[name] = b"".join(pieces)
    return data


class Profile(NamedTuple):
    model: Transcript
    tx: bytes
    cds: bytes
    protein: str

    @property
    def stops(self):
        return self.protein[:-1].count("*")


def protein_issues(p):
    if not p.cds:
        return []
    flags = []
    first = p.model.cds[0][2]
    if p.model.phase_error():
        flags.append("phase_error")
    if first or len(p.cds) % 3:
        flags.append("partial_or_length")
    if not p.protein.startswith("M"):
        flags.append("non_atg")
    if not p.protein.endswith("*"):
        flags.append("no_terminal_stop")
    if p.stops:
        flags.append("internal_stop")
    if "X" in p.protein:
        flags.append("ambiguous")
    return flags


def profile(model, genome, exported):
    # 两条独立路径核对。按 GFF3 坐标直接拼接，再与 gffread 导出序列逐碱基比较。
    tx = splice(model, genome, model.exons)
    if tx != exported:
        raise ValueError("gffread 与外显子拼接结果不符")
    cds = splice(model, genome, model.cds)
    first_phase = model.cds[0][2] if model.cds else 0
    return Profile(model, tx, cds, translate(cds[first_phase:]))


def differences(a, b):
    flags = []
    x, y = a.model, b.model
    moved = (x.chrom, x.strand) != (y.chrom, y.strand)
    if x.gene != y.gene:
        flags.append("gene")
    if moved or (x.start, x.end) != (y.start, y.end):
        flags.append("location")
    if moved or x.exons != y.exons or x.scope != y.scope:
        flags.append("exon_chain")
    if a.tx != b.tx:
        flags.append("transcript")
    if x.cds != y.cds or (moved and x.cds):
        flags.append("cds_blocks")
        if not moved and [c[:2] for c in x.cds] == [c[:2] for c in y.cds]:
            flags.append("phase_only")
    if a.cds != b.cds:
        flags.append("cds_sequence")
    if a.protein != b.protein:
        flags.append("protein")
    return flags


def report(path, fields, rows):
    with path.open("x") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(fields.split())
        writer.writerows(rows)


def coordinates(p):
    if p is None:
        return ["NA"] * 9
    m = p.model
    return [m.gene, f"{m.chrom}:{m.start}-{m.end}:{m.strand}", m.scope,
            ",".join(f"{a}-{b}" for a, b in m.exons), len(p.tx),
            ",".join(f"{a}-{b}:{phase}" for a, b, phase in m.cds) or "NA",
            len(p.cds), len(p.protein.removesuffix("*")), p.stops]


def pairwise(versions, out):
    """共有 ID 逐一比较，增删 ID 单列，避免只比交集。"""
    summary, changed = [], []
    fields = "gene location exon_chain transcript cds_blocks phase_only cds_sequence protein shorter longer"
    for left, right in combinations(versions, 2):
        x, y = versions[left], versions[right]
        counts, genes = Counter(), set()
        for tx in sorted(x.keys() | y.keys()):
            a, b = x.get(tx), y.get(tx)
            if not a or not b:
                flags = ["left_only" if a else "right_only"]
            else:
                flags = differences(a, b)
                if len(b.cds) < len(a.cds):
                    flags.append("shorter")
                if len(b.cds) > len(a.cds):
                    flags.append("longer")
            if flags:
                counts.update(flags)
                genes.update(p.model.gene for p in (a, b) if p)
                changed.append([left, right, tx, ",".join(flags), *coordinates(a), *coordinates(b)])
        summary.append([left, right, len(x.keys() & y.keys()), counts["left_only"], counts["right_only"],
                        len(genes), *(counts[k] for k in fields.split())])
    headers = "gene locus scope exons transcript_nt cds_blocks cds_nt translated_codons internal_stops"
    columns = " ".join(f"{side}_{k}" for side in ("left", "right") for k in headers.split())
    report(out / "changes.tsv", "left right transcript_id changes " + columns, changed)
    report(out / "pairs.tsv", "left right common left_only right_only affected_genes " + fields, summary)


def representatives(versions, selection, source, out):
    """固定实际用于蛋白注释的代表转录本，每个基因只比较一次。"""
    with open(selection) as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    if not rows or len({r["gene_id"] for r in rows}) != len(rows):
        raise ValueError("代表转录本清单为空或 gene_id 重复")
    incompatible, summary = [], []
    for label, profiles in versions.items():
        excluded = stops = 0
        for r in rows:
            gene, tx = r["gene_id"], r["transcript_id"]
            ref, other = versions[source][tx], profiles.get(tx)
            if ref.model.gene != gene or not ref.cds or (
                    r.get("cds_length") and len(ref.cds) != int(r["cds_length"])):
                raise ValueError(f"功能注释代表模型与指定来源不符 {gene} {tx}")
            if other and other.stops:
                stops += 1
            if not other:
                reason = "missing"
            else:
                reason = ",".join(k for k in differences(ref, other)
                                  if k in ("gene", "cds_blocks", "cds_sequence", "protein"))
            if reason:
                excluded += 1
                incompatible.append([label, gene, tx, reason, len(ref.cds), len(other.cds) if other else "NA"])
        summary.append([label, source, len(rows), len(rows) - excluded, excluded, stops])
    report(out / "incompatible.tsv", "version gene_id transcript_id reason source_cds_nt version_cds_nt", incompatible)
    report(out / "representatives.tsv", "version source selected compatible different internal_stop", summary)


def extract(path, genome, folder):
    folder.mkdir()
    gff = folder / "genes.gff3"
    gff.symlink_to(Path(path).resolve(strict=True))
    with gff.open() as src:
        models = read_models(src, {n: len(s) for n, s in genome.items()})
    ids = folder / "ids.txt"
    ids.write_text("\n".join(sorted(models)) + "\n")
    # 沿用旧 09 的 gffread 提取方式。只比较参考序列，不使用样本数据。
    output = folder / "transcripts.fa"
    with (folder / "gffread.log").open("x") as log:
        subprocess.run(["gffread", gff, "-E", "--ids", ids, "-g", "01_genome/genome.fa",
                        "-w", output, "-o", "/dev/null"], stderr=log, check=True)
    exported = fasta(output)
    if exported.keys() != models.keys():
        raise ValueError(f"gffread 的转录本 ID 不符 {sorted(exported.keys() ^ models.keys())[:5]}")
    profiles = {}
    for tx, model in models.items():
        try:
            profiles[tx] = profile(model, genome, exported[tx])
        except ValueError as error:
            raise ValueError(f"{gff} {tx} {error}") from error
    return profiles


def main():
    config = tomllib.loads(Path("reference.toml").read_text())
    out = Path("02_compare")
    if out.exists():
        raise SystemExit(f"{out} 已存在，停止以免覆盖")
    source = Path("01_genome/genome.fa")
    if not Path("01_genome/summary.tsv").is_file() or not source.samefile(config["genome"]):
        raise SystemExit("请先使用同一份组装完成 01_genome")
    labels = config["annotations"]
    if not labels or any(not name.replace("_", "").replace("-", "").isalnum() for name in labels):
        raise ValueError("版本名只使用字母、数字、- 或 _")
    out.mkdir()
    genome = fasta(source)
    previous = fasta(config["previous_transcripts"]) if config.get("previous_transcripts") else None
    versions, stats, issues = {}, [], []
    fields = "phase_error partial_or_length non_atg no_terminal_stop internal_stop ambiguous"
    for name, path in labels.items():
        print("核对外显子和 gffread", name, path, flush=True)
        current = versions[name] = extract(path, genome, out / name)
        flags = Counter()
        for tx, p in current.items():
            errors = protein_issues(p)
            if errors:
                issues.append([name, p.model.gene, tx, len(p.cds), p.stops, ",".join(errors)])
                flags.update(errors)
        # 旧版参考只作回归核对，不参与选择或修补候选。
        old = ["NA"] * 3
        if previous is not None:
            old = [len(previous.keys() - current.keys()), len(current.keys() - previous.keys()),
                   sum(p.tx != previous[t] for t, p in current.items() if t in previous)]
        values = current.values()
        stats.append([name, len({p.model.gene for p in values}), len(values),
                      sum(len(p.model.exons) for p in values), sum(p.model.scope != "EXON" for p in values),
                      sum(len(p.tx) for p in values), sum(bool(p.cds) for p in values),
                      sum(len(p.cds) for p in values), *(flags[k] for k in fields.split()), *old])
    pairwise(versions, out)
    if config.get("representatives"):
        representatives(versions, config["representatives"], config["representatives_source"], out)
    report(out / "protein_issues.tsv", "version gene_id transcript_id cds_nt internal_stops flags", issues)
    report(out / "versions.tsv", "version genes transcripts exon_segments inferred transcript_nt coding cds_nt "
           + fields + " previous_only current_only previous_different", stats)
    print((out / "versions.tsv").read_text(), (out / "pairs.tsv").read_text())


if __name__ == "__main__":
    main()
