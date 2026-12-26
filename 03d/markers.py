"""把 03c 注释转换成逐序列的调查清单，计数和来源判定分开。"""
from collections import defaultdict
from pathlib import Path
import gzip
import sys
import tomllib

ROOT = Path(__file__).resolve().parent.parent
DB = ROOT / "03b"
sys.path.insert(0, str(DB))
from common import fasta, table, write_table

FIELDS = "sequence mature_id star_id genome_loci nc_hit cp_hit te_any metazoa_only metazoa_shared plant_panel extra_id focus core_clade core_family animal_names"


def animal_reference(db):
    """沿用 03c 的物种表和完整动物成熟体。一个序列只保留一组别名。"""
    info = tomllib.loads((db / "database.toml").read_text())["mirbase"]
    species = {r["prefix"]: r for r in table(db / info["species"])}
    names = defaultdict(set)
    for title, seq in fasta(db / info["mature"]):
        name, _, desc = title.split(maxsplit=2)
        record = species.get(name.split("-")[0])
        if record is None:
            record, = (r for r in species.values() if desc.startswith(r["organism"]+" "))
        if record["clade"] == "Metazoa":
            names[seq].add(name)
    if not names:
        raise ValueError("需要包含 Metazoa 的 miRBase 成熟体全库")
    return names


def target_info(r, animal, extra, focus, cores):
    """只在未命中任何主参考时计入动物专查集合。所有匹配方向沿用 03c。"""
    seq, mature, star = r[1], r[3], r[4]
    nuclear = int(r[13])
    nc = bool(r[5] or r[6])
    cp = any(x not in ("0","NA") for x in r[9:11])
    main = bool(nuclear or cp or nc or mature or star)
    category = "genome" if nuclear else ("other" if main else "no_reference")
    labels = animal.get(seq)
    core = cores.get(seq[:20])
    if not (labels or mature or star or core or seq in extra or seq in focus):
        return category, None
    # 用作来源间相对丰度比较的支持集合，TE、叶绿体、ncRNA 和同序动物标签单列。
    supported = bool(mature and nuclear and not (cp or nc or labels) and r[14] in ("0","NA"))
    meta = [seq, mature, star, nuclear, int(nc), int(cp), r[14],
            int(bool(labels) and not main), int(bool(labels) and main), int(supported),
            extra.get(seq,""), focus.get(seq,""), *(core or ("","")), ",".join(sorted(labels or []))]
    return category, meta


def read_markers(path, samples, animal, extra, focus, cores, out):
    """全量注释只读一遍。每个被追踪序列都从 FASTQ 独立计数并对账。"""
    classes, targets, expected = {}, {}, {}
    with gzip.open(path, "rt") as f:
        header = next(f).rstrip("\n").split("\t")
        if (header[:16] != "id sequence length mature_id star_id forward_sources reverse_sources forward_features reverse_features cp_plus cp_minus genome_plus genome_minus genome_loci te_any_loci te_full_loci".split()
                or header[16:] != samples):
            raise ValueError("03c 来源表字段或样本顺序不符")
        for i, line in enumerate(f, 1):
            r = line.rstrip("\n").split("\t")
            seq = r[1]
            category, info = target_info(r, animal, extra, focus, cores)
            classes[seq] = category
            if info:
                targets[seq] = info
                expected[seq] = list(map(int,r[16:]))
    if not classes or len(classes) != i:
        raise ValueError("来源表为空或含重复序列")
    write_table(out/"markers.tsv", FIELDS, targets.values())
    with (out/"animal.fa").open("x") as f:
        for row in targets.values():
            if row[7]:
                print(">"+row[0], row[0], sep="\n", file=f)
    print("03c sequences",len(classes),"tracking",len(targets),flush=True)
    return classes, targets, expected


def optional_panel(path, value):
    result = {}
    if path:
        for row in table(path):
            seq = row["sequence"].upper().replace("U","T")
            if not seq or seq in result or not row[value]:
                raise ValueError(f"{path} 序列重复或标签缺失")
            result[seq] = row[value]
    return result


def trace_cores(path):
    cores = {}
    if path:
        for row in table(path):
            seq, marker = row["SEQ"].upper().replace("U","T"), (row["CLADE"], row["FAMILY_ID"])
            if len(seq) != 20 or cores.setdefault(seq,marker) != marker:
                raise ValueError("只接受唯一对应一个谱系/家族的 20 nt 核心")
    return cores
