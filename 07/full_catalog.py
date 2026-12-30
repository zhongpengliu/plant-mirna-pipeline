"""07 参考扩展表。先合并完整序列，再从一份计数矩阵投影出兼容的 S1–S3 子集。"""
from collections import Counter, defaultdict
from pathlib import Path

from tables import indexed, table

PANEL = Path("../05/05a/reference.tsv")
TAGS = ("taxon mature_sources mature_accessions star_sources star_accessions reference_labels "
        "reference_parents reference_outcomes reference_models").split()


def join(values):
    return ",".join(sorted(set(values)))


def unique_panel(rows):
    panel = {r["sequence"]:r for r in rows}
    if len(rows)!=len(panel) or "" in panel or any(set(seq)-set("ACGT") for seq in panel):
        raise ValueError("参考面板序列重复或非法")
    return panel


def role(r):
    if r.get("mature_sources"):
        return "mature_and_star" if r.get("star_sources") else "mature"
    return "star" if r.get("star_sources") else "none"


def reference_scope(enabled):
    """按 05a 的范围区分未选亚种、未选数据库和其他植物。未纳入的记录不提名。"""
    summary = PANEL.with_name("reference_scope.tsv")
    records = PANEL.with_name("reference_scope_records.tsv")
    for path in (PANEL, summary, records):
        if enabled != (path.exists() or path.is_symlink()):
            raise ValueError(("05a 参考表和 06 双臂不配套", path))
    if not enabled:
        return [], set(), {}
    scope = table(summary)
    choices = {(r["taxon"],r["source"]):r["selected"] for r in scope}
    if (len({r["target_taxon"] for r in scope}) != 1 or len(choices) != len(scope)
            or "1" not in choices.values() or not set(choices.values()) <= {"0","1"}):
        raise ValueError("05a 参考范围为空、重复或相互矛盾")
    counts, excluded, sources = Counter(), set(), defaultdict(set)
    for r in table(records):
        key = r["taxon"],r["source"]
        if choices.get(key) != r["selected"] or r["role"] not in ("mature","star"):
            raise ValueError(("05a 参考登记与范围不符",key))
        counts[key,r["role"]] += 1
        if r["selected"]=="1":
            sources[r["sequence"],r["role"]].add(r["source"])
        elif r["role"]=="mature":
            excluded.add(r["sequence"])
    for r in scope:
        if (r["selected"]=="1") != (r["reason"] in ("target","explicit_subspecies")):
            raise ValueError(("纳入状态和选择依据冲突",r["taxon"],r["source"]))
        for role in ("mature","star"):
            if counts[(r["taxon"],r["source"]),role] != int(r[role]):
                raise ValueError(("05a 参考登记数不符",r["taxon"],r["source"],role))
    panel = unique_panel(table(PANEL))
    for seq,r in panel.items():
        for role in ("mature","star"):
            if join(sources[seq,role]) != r[role+"_sources"]:
                raise ValueError(("参考面板与所选来源不符",seq,role))
    return scope, excluded, panel


def combine(features, pairs, panel, enabled, excluded):
    """仅把范围内的同物种成熟体独立加入。星链只在存在候选双臂时参与定量。"""
    tools,models,results = (defaultdict(set) for _ in range(3))
    for d in pairs.values():
        support = set(filter(None,d["duplex_tools"].split(",")))
        refs = set(filter(None,d.get("reference_models","").split(",")))
        kind = "both" if support and refs else ("prediction" if support else "reference")
        if (not (support or refs) or len(support)!=int(d["duplex_tool_count"])
                or (enabled and d["origin"]!=kind) or (not enabled and refs)):
            raise ValueError(("双臂来源或工具数错误",d["duplex_id"]))
        for arm in ("5p","3p"):
            s = d[arm+"_seq"]
            tools[s].update(support)
            models[s].update(refs)
            results[s].add(d["result"])
    known = {s for s,r in panel.items() if r["mature_sources"]}
    if any(s not in results and r["reference_models"] for s,r in panel.items()):
        raise ValueError("参考模型缺少 06 双臂记录")
    data = {f["sequence"]:f for f in features}
    if len(data)!=len(features) or results.keys()!=data.keys():
        raise ValueError("双臂和原序列集合不一致")
    rows = []
    extra = sorted(known-data.keys())
    for i,s in enumerate(extra,1):
        r = panel[s]
        data[s] = dict(sequence_id=f"K{i:06d}", sequence=s, length=str(len(s)), sequence_grade="NA",
                       detection="DETECTED" if int(r["clean_total"]) else "NOT_DETECTED",
                       locus_grades="NA", duplexes="", homology="identical", te="not_assessed", **{
                           k:r[k] for k in ("clean_total","detected_libraries","genome_loci","nc_types")})
    for s,f in data.items():
        r = panel.get(s,{})
        if join(models[s])!=r.get("reference_models",""):
            raise ValueError(("参考模型与 06 归属不一致",s))
        if r and any(f[k]!=r[k] for k in ("clean_total","detected_libraries","genome_loci","nc_types")):
            raise ValueError(("参考与双臂证据冲突",s))
        reference_role = role(r) if enabled else "not_assessed"
        if not enabled:
            match = "not_assessed"
        elif s in known:
            match = "same_species_mature"
        elif r.get("star_sources"):
            match = "same_species_star"
        elif s in excluded:
            match = "outside_scope_mature"
        elif f["homology"]=="identical":
            match = "other_plant_mature"
        else:
            match = f["homology"]
        status = "Pass" if "Pass" in results[s] else ("Fail" if "Fail" in results[s] else "NOT_SCORED")
        if (status=="Pass")!=(f["sequence_grade"] in ("S1","S2")):
            raise ValueError(("序列分级与官方判定不符",s))
        origin = "both" if tools[s] and models[s] else ("prediction" if tools[s] else
                 ("reference" if models[s] else "sequence_only"))
        keep = ("sequence_id sequence length sequence_grade detection clean_total detected_libraries "
                "genome_loci nc_types te locus_grades duplexes homology").split()
        rows.append(dict(**{k:f[k] for k in keep}, origin=origin, prediction_tools=join(tools[s]),
                         reference_match=match, reference_role=reference_role, validation_status=status,
                         all_results=join(results[s]), **{k:r.get(k,"") for k in TAGS}))
    return rows


def full_catalog(features, pairs):
    enabled = any("origin" in d for d in pairs.values())
    scope, excluded, panel = reference_scope(enabled)
    return combine(features,pairs,panel,enabled,excluded), scope


def check_full(info,features,counts,rpm):
    full = indexed("07a/sequence_evidence.tsv","sequence_id")
    all_counts = indexed("07b/counts_all.tsv","sequence_id")
    all_rpm = indexed("07b/rpm_all.tsv","sequence_id")
    pairs = indexed("../06/06c/duplex.tsv","duplex_id")
    expected, scope = full_catalog(list(features.values()),pairs)
    path = Path("07a/reference_scope.tsv")
    if bool(scope) != (path.exists() or path.is_symlink()) or (scope and table(path)!=scope):
        raise ValueError("07a 参考范围与 05a 不符")
    if list(full.values())!=expected or not (full.keys()==all_counts.keys()==all_rpm.keys()):
        raise ValueError("扩展分级或矩阵与证据不一致")
    panel = unique_panel(table(PANEL)) if PANEL.exists() else {}
    summary = []
    for s,row in info.items():
        total = ref = extra = 0
        for k,r in full.items():
            c,p = all_counts[k],all_rpm[k]
            n = int(c[s])
            if (list(c)!=["sequence_id",*info] or list(p)!=list(c) or n<0
                    or p[s]!=f'{n*1e6/int(row["clean"]):.8f}'):
                raise ValueError(("扩展计数或 RPM 错误",k,s))
            if k in features:
                if counts[k]!=c or rpm[k]!=p:
                    raise ValueError(("兼容矩阵不等于总矩阵子集",k))
            elif r["sequence_grade"]!="NA" or r["origin"]!="sequence_only" or not r["mature_sources"]:
                raise ValueError(("未评分参考序列归属错误",k))
            else:
                extra+=n
            seq = r["sequence"]
            if seq in panel and n!=int(panel[seq][s]):
                raise ValueError(("参考与 03c 逐样本读数不一致",k,s))
            if r["mature_sources"]:
                ref+=n
            total+=n
        if total>int(row["clean"]):
            raise ValueError(("全目录合计超过 Clean reads",s))
        summary.append(dict(sample=s,clean=row["clean"],all_catalog=total,duplex_catalog=total-extra,
                            sequence_only=extra,known_mature_inclusive=ref))
    return summary,scope
