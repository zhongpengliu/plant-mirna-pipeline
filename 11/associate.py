"""11 表格关联。证据只从本比较两组、同一成熟序列与基因的单条记录取回。"""
from collections import Counter, defaultdict
import sys
from pathlib import Path
sys.path.insert(0,"../09")
from tables import rows, indexed, joined, save
from annotate import PAIRS, DE, role_and_background

# 即使三个软件均零命中，也保留完整表头。字段顺序沿用 09d。
ASSOCIATIONS = (PAIRS + " " + DE + " role background evidence stable unshared_T1 evaluated_groups "
                "supported_libraries supported_bonds other_matches assignment candidates library record_id "
                "transcript_id position genomic_bond category raw U W_compatible location match "
                "mfe_ratio p_nominal structure umi")


def checked_comparisons(data, guides):
    """按每条查询和比较核对预测数，防止缺行被当作零命中。"""
    observed = Counter()
    expected = {}
    for row in guides:
        key = row["comparison"], row["sequence_id"]
        if key in expected:
            raise ValueError(f"09d 的查询重复 {key}")
        expected[key] = row
    pairs = {}
    for row in rows("../09/09c/pairs.tsv"):
        key = row["sequence_id"],row["gene_id"]
        if not all(key) or key in pairs:
            raise ValueError(f"09c 的序列与基因关系缺少编号或重复 {key}")
        pairs[key] = row
    seen = set()
    for row in data:
        key = row["comparison"],row["sequence_id"]
        pair = pairs.get((row["sequence_id"],row["gene_id"]))
        if (not pair or any(row[k] != pair[k] for k in PAIRS.split())
                or key not in expected or (key,row["gene_id"]) in seen
                or any(row[k] != expected[key][k] for k in ("grade "+DE).split())):
            raise ValueError(f"关系重复或与 09d 表达信息不符 {key} {row['gene_id']}")
        role, background = role_and_background(expected[key], pair["tier"])
        if (row["role"],row["background"]) != (role,str(background)):
            raise ValueError(f"关系分层或背景与 09d 规则不符 {key} {row['gene_id']}")
        seen.add((key,row["gene_id"]))
        observed[key,row["tier"]] += 1
    counts = {(key,t):int(row[t]) for key,row in expected.items() for t in ("T1","T2","T3")}
    if not expected or observed != Counter(counts) or len(seen) != len(pairs)*len({k[0] for k in expected}):
        raise ValueError("09d 的查询与靶标关系数不符")
    return sorted({key[0] for key in expected})


def order(x):
    # 同级先展示单一候选及唯一定位峰。所有记录仍在 10e，禁止跨库拼凑最佳指标。
    return (x["evidence"],x["assignment"]!="UNIQUE_QUERY",int(x["category"]),-int(x["U"]),
            x["library"],x["genomic_bond"],x["transcript_id"],int(x["position"]))


def associate(evidence_rows, lib, unshared):
    hits = defaultdict(list)
    for x in evidence_rows:
        hits[x["sequence_id"],x["gene_id"]].append(x)
    for r in rows("../09/09d/pairs_by_contrast.tsv"):
        key = r["sequence_id"],r["gene_id"]
        groups = {r["numerator"],r["denominator"]}
        block = [x for x in hits[key] if x["group"] in groups]
        # 若某基因的 T1 位点无峰，另一个 T2 位点的峰保留在补充表，不升级 T1。
        direct = [x for x in block if x["match"]==r["tier"] and x["match"] in ("T1","T2")]
        partial = [x for x in block if x["match"] in ("REGION_ONLY","NEAR_1NT","NONCANONICAL")]
        x = min(direct or partial,key=order,default={})
        evidence = x.get("evidence","E0" if groups & lib else "NA")
        stable = r["depth_check"]=="KEPT" and r["all_scales"]=="1"
        supporting = [v for v in direct if v["evidence"] in ("E1","E2")]
        yield dict(**r,evidence=evidence,stable=int(stable),unshared_T1=int(key in unshared),
                   evaluated_groups=joined(groups & lib),
                   supported_libraries=joined(v["library"] for v in supporting),
                   supported_bonds=joined(v["genomic_bond"] for v in supporting),
                   other_matches=joined(v["match"] for v in block if v not in direct),
                   **{k:x.get(k,"") for k in ("assignment","candidates","library","record_id","transcript_id",
                      "position","genomic_bond","category","raw","U","W_compatible","location","match",
                      "mfe_ratio","p_nominal","structure","umi")})


def check_associations(records, expected):
    """按比较、成熟序列和基因逐行核对 11b 与本次 09d、10e，不依赖文件行序。"""
    pending = {(r["comparison"], r["sequence_id"], r["gene_id"]): r for r in records}
    if len(pending) != len(records):
        raise ValueError("11b 出现重复关系")
    for row in expected:
        key = row["comparison"], row["sequence_id"], row["gene_id"]
        actual = pending.pop(key, None)
        if actual is None or actual.keys() != row.keys():
            raise ValueError(f"11b 关系缺行或字段不符，或 09d 关系重复 {key}")
        for field, value in row.items():
            if actual[field] != str(value):
                raise ValueError(f"11b 的 {field} 与 09d、10e 不符 {key}")
    if pending:
        raise ValueError(f"11b 含有 09d 之外的关系 {next(iter(pending))}")


def rank(x):
    if x["role"]=="CATALOG":
        return "CATALOG"
    if x["role"]!="S1_PRIMARY":
        return "P4"
    if x["evidence"]=="E1" and x["assignment"]=="UNIQUE_QUERY" and str(x["stable"])=="1":
        return "P1"
    if x["evidence"] in ("E1","E2"):
        return "P2"
    return "P3"
