"""sRNAminer 格式适配：读原前体/双臂坐标，保留全部逐文库调用。

不换算坐标、不预测另一臂、不补侧翼；基因组核验仍由 02 完成。
Lib_Num 保留在原表，不把它当作独立文库数。samples 只统计与当前
前体版本完全匹配的调用；不同边界或双臂的调用保留但不强行关联。
"""

from collections import defaultdict
from pathlib import Path
from urllib.parse import unquote

from .common import SOURCE_COLS, dna, read_table


CANDIDATE_FIELDS = (
    "tool", "export_id", "miRNA_ID", "Chr_ID", "Strand", "Precursor_Start",
    "Precursor_End", "Precursor_Seq", "Mature_Seq", "Star_Seq", "Mature_ARM",
    "Lib_Num", "Source", "Flag",
)
CALL_FIELDS = ("sample", "source_file", "miRNA_ID", "ChrID", "Strand",
               "Precursor_Start", "Precursor_End", "Precursor_Seq", "Mature_Seq", "Star_Seq")


def read_gff(path):
    """直接读取 GFF 的闭区间；不用序列首次出现位置反推候选臂。"""
    if not path.is_file():
        raise SystemExit(f"缺少输入：{path}")
    parents, children, seen = {}, defaultdict(list), set()
    for number, line in enumerate(path.read_text().splitlines(), 1):
        if not line or line.startswith("#"):
            continue
        fields = line.split("\t")
        if len(fields) != 9:
            raise SystemExit(f"GFF 列数不是 9：{path}:{number}")
        chrom, _, kind, start, end, _, strand, _, text = fields
        attrs = dict(part.split("=", 1) for part in text.split(";") if "=" in part)
        attrs = {key: unquote(value) for key, value in attrs.items()}
        if not {"ID", "seq"} <= attrs.keys() or attrs["ID"] in seen:
            raise SystemExit(f"GFF 缺 ID/seq 或编号重复：{path}:{number}")
        seen.add(attrs["ID"])
        record = dict(chrom=chrom, strand=strand, start=start, end=end, **attrs)
        if kind == "miRNA_primary_transcript":
            parents[attrs["ID"]] = record
        elif kind == "miRNA" and attrs.get("Parent") == attrs.get("Derives_from"):
            children[attrs["Parent"]].append(record)
        else:
            raise SystemExit(f"不支持的 GFF 类型/父子关系：{path}:{number}")
    return parents, children


def proposal_key(item, chrom_field):
    """逐库表没有臂坐标；只能匹配完整原前体及两条臂序列，不声称已核对逐库臂坐标。"""
    return (item[chrom_field], item["Strand"], item["Precursor_Start"],
            item["Precursor_End"], dna(item["Precursor_Seq"]),
            tuple(sorted((dna(item["Mature_Seq"]), dna(item["Star_Seq"])))))


def collect_srnaminer(directory):
    path = directory / "candidates.tsv"
    candidates = read_table(path, required=CANDIDATE_FIELDS)
    calls = read_table(directory / "library_candidates.tsv", required=CALL_FIELDS)
    parents, children = read_gff(directory / "candidates.gff3")
    names = [item["miRNA_ID"] for item in candidates]
    if not candidates or not calls or "" in names or len(set(names)) != len(names):
        raise SystemExit("sRNAminer 表为空或候选原编号为空/重复")
    if any(not row[field] for row in calls for field in CALL_FIELDS):
        raise SystemExit("sRNAminer 逐库调用缺少文库、坐标或序列")
    expected = {f"{item['miRNA_ID']}-{item['Flag']}" for item in candidates}
    if (set(parents) | set(children)) - expected:
        raise SystemExit("sRNAminer GFF 含候选表未登记的前体/双臂")
    by_key, source_for_key = defaultdict(list), defaultdict(list)
    for call in calls:
        by_key[proposal_key(call, "ChrID")].append(call)

    sources = []
    for number, item in enumerate(sorted(candidates, key=lambda r: r["miRNA_ID"]), 1):
        sid, name = f"SR{number:06d}", item["miRNA_ID"]
        parent_id = f"{name}-{item['Flag']}"
        key, notes = proposal_key(item, "Chr_ID"), []
        members = by_key[key]
        source_for_key[key].append(sid)
        row = {column: "" for column in SOURCE_COLS}
        row.update(source_id=sid, tool="sRNAminer", original_id=name,
                   chrom=item["Chr_ID"], strand=item["Strand"], coordinate_basis="REPORTED",
                   reported_interval=f"{item['Chr_ID']}:{item['Precursor_Start']}-{item['Precursor_End']}",
                   start=item["Precursor_Start"], end=item["Precursor_End"],
                   precursor_seq=dna(item["Precursor_Seq"]), upstream_table=str(path.resolve()))
        parent = parents.get(parent_id, {})
        if (item["tool"] != "sRNAminer" or item["export_id"] != "sRNAminer_" + name
                or any(parent.get(field) != row[field]
                       for field in ("chrom", "strand", "start", "end"))
                or dna(parent.get("seq", "")) != row["precursor_seq"]):
            notes.append("ERROR: sRNAminer GFF 前体与候选表不一致")
        arms = children[parent_id]
        if len(arms) != 2:
            notes.append("ERROR: sRNAminer GFF 不是完整的两条候选臂")
        mature_side = {"Five": "5p", "Three": "3p"}.get(item["Mature_ARM"])
        for arm, role in ((1, "mature"), (2, "star")):
            side = mature_side if arm == 1 else {"5p": "3p", "3p": "5p"}.get(mature_side)
            found = [r for r in arms if r["ID"] == f"{parent_id}-{side}-{role}"]
            row[f"arm{arm}_seq"] = dna(item["Mature_Seq" if arm == 1 else "Star_Seq"])
            if len(found) != 1:
                notes.append(f"ERROR: sRNAminer 第{arm}条臂的 GFF 编号/方向缺失或冲突")
                continue
            child = found[0]
            row[f"arm{arm}_start"], row[f"arm{arm}_end"] = child["start"], child["end"]
            if ((child["chrom"], child["strand"]) != (row["chrom"], row["strand"])
                    or dna(child["seq"]) != row[f"arm{arm}_seq"]):
                notes.append(f"ERROR: sRNAminer 第{arm}条臂与候选表不一致")
        representative = [r for r in members if Path(r["source_file"]).name == item["Source"]]
        if len(representative) != 1:
            notes.append("ERROR: sRNAminer Source 不能对应唯一的原版本代表调用")
        samples = sorted({r["sample"] for r in members})
        row.update(samples=",".join(samples), sample_count=str(len(samples)),
                   call_count=str(len(members)),
                   source_candidate_ids=",".join(sorted(f"{r['sample']}:{r['miRNA_ID']}" for r in members)))
        if item["Lib_Num"] != str(len(samples)):
            notes.append(f"INFO: 作者 Lib_Num={item['Lib_Num']}；当前版本精确匹配文库数={len(samples)}")
        row["source_note"] = "; ".join(notes)
        sources.append(row)

    # 所有调用均保留；无精确版本关联不代表假阳性，更不直接送入评分。
    calls_out = []
    for call in calls:
        ids = source_for_key.get(proposal_key(call, "ChrID"), [])
        calls_out.append(dict(source_id=",".join(ids),
                              match_status="EXACT_VERSION" if ids else "NO_EXACT_VERSION", **call))
    return sources, calls_out
