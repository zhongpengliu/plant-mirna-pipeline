"""03 内部共用：读取输入、恢复编号、写表；不是独立运行步骤。"""

import csv
import hashlib
from pathlib import Path


ROOT = Path(__file__).resolve().parents[3]
TOOLS = {
    "TargetFinder": ("targetfinder", "targets.raw.tsv"),
    "psRobot": ("psrobot", "targets.raw.gTP"),
    "sRNAminer": ("srnaminer", "targets.raw.tsv"),
    "TAPIR": ("tapir", "targets.raw.txt"),
    "MiRNATarget": ("mirnatarget", "targets.tsv"),
}
FIELDS = ("tool", "mature_id", "transcript_id", "gene_id", "gene_mapping", "strand",
          "target_start", "target_end", "mature_start", "mature_end", "raw_score",
          "coordinate_status", "support_eligible", "target_non_acgt_nt", "review_reason",
          "mature_sequence", "target_sequence", "mirna_aln_3to5", "target_aln_5to3",
          "source_file", "source_line", "raw_start", "raw_end", "details_json")


def rows(path, required=()):
    with Path(path).open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        header = reader.fieldnames or []
        if len(header) != len(set(header)) or not set(required) <= set(header):
            raise ValueError(f"表头缺列或重复：{path}；需要 {', '.join(required)}")
        for row in reader:
            if None in row or None in row.values():
                raise ValueError(f"表格列数不一致：{path}:{reader.line_num}")
            yield row


def fasta_records(path):
    name, parts, seen = None, [], set()
    with Path(path).open() as handle:
        for line in handle:
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(parts)
                name, parts = line[1:].strip(), []
                if not name or any(c.isspace() for c in name) or name in seen:
                    raise ValueError(f"FASTA 编号为空、重复或含空白：{path}")
                seen.add(name)
            elif line.strip():
                if name is None:
                    raise ValueError(f"FASTA 缺少标题：{path}")
                parts.append(line.strip().upper().replace("U", "T"))
    if name is not None:
        yield name, "".join(parts)


def sha256(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def write_table(path, fields, records):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_suffix(path.suffix + ".partial")
    with temporary.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(records)
    temporary.replace(path)


def inputs(root):
    """01 原序列与 02 短编号副本逐条相等，才能把软件结果放回原编号。"""
    module = Path(root) / "modules/_09_tier12_20261119"
    prepared = module / "02_predict/inputs"
    sequences = {kind: dict(fasta_records(prepared / "sequences" / f"{kind}.fa"))
                 for kind in ("mature", "transcripts")}
    ids = {}
    for row in rows(prepared / "id_map.tsv", ("sequence_type", "tool_id", "original_id", "length_nt")):
        key = row["sequence_type"], row["tool_id"]
        if key in ids or row["sequence_type"] not in sequences:
            raise ValueError("02 编号表重复或类型未知")
        ids[key] = row["original_id"], int(row["length_nt"])
    expected = {(kind, name) for kind, records in sequences.items() for name in records}
    if set(ids) != expected or any(not seq for records in sequences.values() for seq in records.values()):
        raise ValueError("02 FASTA 与编号表的条目不一致或存在空序列")
    if len(set(sequences["mature"].values())) != len(sequences["mature"]):
        raise ValueError("成熟序列输入仍有重复序列；本步应沿用 07 的不同成熟序列表达单位")
    for kind, records in sequences.items():
        alphabet = set("ACGT" if kind == "mature" else "ACGTRYSWKMBDHVN")
        if any(set(sequence) - alphabet for sequence in records.values()):
            raise ValueError(f"FASTA 含未支持的碱基：{kind}")
        original = {ids[kind, name][0]: sequence for name, sequence in records.items()}
        if len(original) != len(records) or not records:
            raise ValueError(f"02 原编号重复或 FASTA 为空：{kind}")
        seen = set()
        for name, sequence in fasta_records(module / "01_prepare_inputs/results/sequences" / f"{kind}.fa"):
            if original.get(name) != sequence:
                raise ValueError(f"01 与 02 不是同一批序列：{kind}/{name}")
            seen.add(name)
        if seen != set(original) or any(len(seq) != ids[kind, name][1] for name, seq in records.items()):
            raise ValueError(f"01/02 条目数或长度不一致：{kind}")
    gene_path = module / "01_prepare_inputs/results/tables/transcript_gene_map.tsv"
    genes = {}
    for row in rows(gene_path, ("transcript_id", "gene_id", "gene_mapping")):
        if row["transcript_id"] in genes:
            raise ValueError("转录本—基因对应表存在重复编号")
        genes[row["transcript_id"]] = row["gene_id"], row["gene_mapping"]
    if any(ids["transcripts", name][0] not in genes for name in sequences["transcripts"]):
        raise ValueError("转录本—基因对应表不完整")
    return sequences, ids, genes
