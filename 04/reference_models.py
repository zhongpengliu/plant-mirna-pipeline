"""04 参考分支。按数据库内的亲本关系构建双臂，所有坐标均为 1-based 闭区间。"""
from collections import Counter, defaultdict
from typing import NamedTuple
from functools import lru_cache
from pathlib import Path
import re
import subprocess

from readers import Arm, fasta, table
from reference_scope import SOURCES


class ReferenceData(NamedTuple):
    parents: dict
    children: dict
    entries: list
    scope_rows: list
    records: list


def load_species(folder, scope):
    """03b 的角色编号只在相应 FASTA 中使用。没有本物种记录允许返回空集合。"""
    sequences = {k: fasta(folder/f"{k}.fa") for k in ("mature", "star", "hairpin")}
    parents, children, entries = {}, defaultdict(list), {}
    required = "sequence_id source taxon accession label family role precursor_accessions relationship".split()
    counts, records = defaultdict(Counter), []
    used = defaultdict(set)
    for r in table(folder/"annotation.tsv"):
        if list(r) != required or None in r.values() or not all(r[k] for k in ("source","accession","taxon","role","label")):
            raise ValueError("03b annotation.tsv 格式或必填字段错误")
        role, sid = r["role"], r["sequence_id"]
        if role not in sequences or sid not in sequences[role]:
            raise ValueError(("参考注释与 FASTA 不符", role, sid))
        used[role].add(sid)
        name, db, acc = r["taxon"], r["source"], r["accession"]
        if db not in SOURCES:
            raise ValueError(("不支持的参考来源", db))
        if not scope.related(name):
            continue
        counts[name, db][role] += 1
        selected, _ = scope.decision(name, db)
        r["sequence"] = sequences[role][sid]
        if role != "hairpin":
            records.append((name, db, role, acc, r["label"], sid, r["sequence"],
                            r["precursor_accessions"], selected))
        if not selected:
            continue
        if (name, db, role, acc) in entries:
            raise ValueError(("同一学名和数据库内编号重复", name, db, role, acc))
        entries[name, db, role, acc] = r
        links = r["precursor_accessions"].split(",") if r["precursor_accessions"] else []
        if role == "hairpin":
            if links != [acc] or r["relationship"] not in ("self","source_ID"):
                raise ValueError(("前体自身编号不一致", db, acc))
            parents[name, db, acc] = r
        elif links:
            if (len(set(links)) != len(links) or not all(links)
                    or (db == "PmiREN" and (links != [acc] or r["relationship"] != "source_ID"))
                    or (db == "miRBase" and r["relationship"] != "name_and_sequence")):
                raise ValueError(("亲本关系冲突", db, acc))
            for hp in links:
                children[name, db, hp].append(r)
        elif r["relationship"] not in ("unresolved","no_precursor","conflicting_sequence"):
            raise ValueError(("缺失亲本编号", db, acc))
    if not used["mature"] or any(used[k] != seqs.keys() for k,seqs in sequences.items()):
        raise ValueError("03b 记录缺失或存在未注释的 FASTA 编号")
    for sub in scope.subspecies:
        if not any(counts[sub, db]["mature"] for db in scope.sources):
            raise ValueError(("指定亚种在所选数据库无成熟体记录", sub))
    # 同编号的星链已明确与亲本冲突时，保留成熟体计数，不另推一条星链替代。
    for (name,db,role,acc),r in entries.items():
        if db=="PmiREN" and role=="star" and r["relationship"]=="conflicting_sequence":
            key = (name, db, "mature", acc)
            if key not in entries:
                raise ValueError(("冲突星链缺少对应的成熟体", key))
            entries[key]["partner_conflict"] = True
    for key, arms in children.items():
        if key not in parents or any(r["sequence"] not in parents[key]["sequence"] for r in arms):
            raise ValueError(("参考双臂和亲本对不上", key))
    arms = [entries[k] for k in sorted(entries) if k[2] != "hairpin"]
    return ReferenceData(parents, children, arms, list(scope.summary(counts)), sorted(records))


def locate_hairpins(genome, prefix, parents, out):
    """Bowtie 1 取所有精确锚点，正反链均逐碱基复核完整前体，不按位点数截断。"""
    queries = {r["sequence_id"]:r["sequence"] for r in parents.values()
               if not set(r["sequence"])-set("ACGT") and len(r["sequence"]) >= 2}
    hits = defaultdict(set)
    if not queries:
        return hits
    query = out/"hairpins.fa"
    with query.open("x") as f:
        for name, hp in sorted(queries.items()):
            # 长前体仅用前 256 nt 检索，以下仍要求整条相同。
            print(">"+name, hp[:256], sep="\n", file=f)
    path = out/"matches.sam"
    large = ["--large-index"] if Path(str(prefix)+".1.ebwtl").is_file() else []
    subprocess.run(["bowtie",*large,"-f","-v","0","-a","-S","-p","4","-x",str(prefix),
                    str(query),str(path)],check=True)
    seen, unmapped = set(), set()
    with path.open() as f:
        for line in f:
            if line.startswith("@"):
                continue
            name, flag, chrom, pos, _, cigar, rest = line.split("\t",6)
            hp, flag = queries[name], int(flag)
            seen.add(name)
            if flag & 4:
                unmapped.add(name)
                continue
            if cigar != f"{len(hp[:256])}M":
                raise ValueError(("意外的前体比对格式", name, cigar))
            strand = "-" if flag & 16 else "+"
            a = int(pos) - (len(hp)-len(hp[:256]) if strand=="-" else 0)
            b = a+len(hp)-1
            if 1 <= a and b <= genome.index[chrom][0] and genome.get(chrom,strand,a,b) == hp:
                hits[name].add((chrom,strand,a,b))
            elif len(hp) <= 256:
                raise ValueError(("Bowtie 索引与基因组不一致", name, chrom, pos))
    if seen != queries.keys() or unmapped.intersection(hits):
        raise ValueError("前体比对缺失或相互矛盾")
    return hits


def star_interval(start, end, structure):
    """与 miRScore 0.3.7 的 get_s_rels 同口径。仅生成候选，不提供实测支持。"""
    import RNA
    pairs = RNA.ptable(structure)
    right = next((pairs[i]+i-start+2 for i in range(start,end) if pairs[i]), None)
    left = next((pairs[i]-(end-2-i) for i in range(end-2,start,-1) if pairs[i]), None)
    if left is None or right is None or not (1 <= left <= right <= len(structure)):
        return None
    return left,right


@lru_cache(maxsize=256)
def fold(seq):
    import RNA
    return RNA.fold(seq)[0]


def side(label):
    hit = re.search(r"-([35]p)(?:\.?\d+)?$", label.lower())
    return hit[1] if hit else ""


def partner(guide, siblings, hp, limits):
    """PmiREN 优先用同 ID 的星链。miRBase 仅接收明确的一对异臂，余者独立推断。"""
    seq = guide["sequence"]
    if guide.get("partner_conflict"):
        return None,"conflicting_partner"
    i = hp.index(seq)
    if hp.find(seq,i+1) != -1:
        return None,"repeated_guide"
    arm = side(guide["label"])
    if guide["source"] == "PmiREN":
        explicit = [s for s in siblings if s["role"]=="star"]
    else:
        others = [s for s in siblings if s["role"]=="mature"]
        explicit = [s for s in others if arm and side(s["label"]) and side(s["label"])!=arm]
        if len(others)!=2:
            explicit = []
    if len(explicit)>1:
        raise ValueError(("星链编号冲突", guide["accession"]))
    if explicit:
        other = explicit[0]["sequence"]
        j = hp.index(other)
        basis = "annotated_star" if explicit[0]["role"]=="star" else "paired_mature"
    else:
        interval = star_interval(i+1,i+len(seq),fold(hp))
        if not interval:
            return None,"unresolved_partner"
        left,right = interval
        j,other,basis = left-1,hp[left-1:right],"inferred_partner"
    if not limits[0] <= len(other) <= limits[1]:
        return None,"partner_out_of_range"
    if hp.find(other)!=j or hp.find(other,j+1)!=-1:
        return None,"repeated_partner"
    if i+len(seq)>j and j+len(other)>i:
        return None,"overlapping_arms"
    if arm and arm!=("5p" if i<j else "3p"):
        return None,"arm_label_conflict"
    return sorted([(i,seq),(j,other)]),basis


def project(start,end,strand,offset,seq):
    if strand not in ("+","-") or not 0 <= offset <= end-start+1-len(seq):
        raise ValueError("双臂相对前体的位置或方向异常")
    a = start+offset if strand=="+" else end-offset-len(seq)+1
    return Arm(a,a+len(seq)-1,seq)
