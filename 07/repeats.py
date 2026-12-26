"""07d 为每条臂和每对双臂补充重复家族。原始分级、序列和矩阵只读。"""
from collections import Counter
import json
from pathlib import Path
import sys
import tomllib

from catalog import local_only
from repeat_intervals import intersect, library
from tables import indexed, new_folder, table, write

# 与 04、05 共用同一个按链读 FASTA 的函数。
sys.path.append(str(Path(__file__).resolve().parents[1]/"04"))
from readers import Genome

ARM_FIELDS = "duplex_id arm sequence_id locus_id chrom strand start end".split()


def references(root):
    config = tomllib.loads((root/"reference.toml").read_text())
    ref = root/"01_genome"
    for name, file in (("genome","genome.fa"), ("te","TE.gff"), ("repeat_families","repeat_families.fa")):
        path = ref/file
        if name in config:
            if not path.is_file() or not path.samefile(root/config[name]):
                raise ValueError(f"{path} 与 03a 的 {name} 不一致")
        elif path.exists() or path.is_symlink() or name == "genome":
            raise ValueError(f"{name} 未在 03a 配置中登记")
    if "repeat_families" in config and "te" not in config:
        raise ValueError("家族库缺少配套的重复区间")
    families = library(ref/"repeat_families.fa") if "repeat_families" in config else {}
    return ref/"TE.gff" if "te" in config else None, ref/"genome.fa", families


def check_assembly(path, arms, features):
    genome = Genome(path)
    with genome.file:
        for a in arms:
            found = genome.get(a["chrom"],a["strand"],int(a["start"]),int(a["end"]))
            if found != features[a["sequence_id"]]["sequence"]:
                raise ValueError((a["duplex_id"],a["arm"],"参考序列不符"))
    return {chrom:values[0] for chrom,values in genome.index.items()}


def bases(hits):
    # 相同或相交的区间只计一次。不同类别的并集不能直接相加。
    return len({i for h in hits for i in range(h["overlap_start"],h["overlap_end"]+1)})


def labels(hits, field):
    return ",".join(sorted({h[field] for h in hits if h[field]}))


def status(groups, assessed):
    if not assessed:
        return "not_assessed"
    if not groups:
        return "no_overlap"
    if "te" in groups:
        return "te_overlap"
    return next(iter(groups))+"_only" if len(groups)==1 else "mixed"


def evidence(hits, assessed):
    groups = {h["group"] for h in hits}
    return dict(status=status(groups,assessed), groups=labels(hits,"group"),
                classes=labels(hits,"label"), families=labels(hits,"family"),
                repeat_nt=bases(hits) if assessed else "NA",
                te_nt=bases([h for h in hits if h["group"]=="te"]) if assessed else "NA")


def annotate(arms, pairs, features, hits, assessed, lengths):
    links, details, by_arm = [], [], {}
    for a in arms:
        d, side, sid = a["duplex_id"], a["arm"], a["sequence_id"]
        pair = pairs[d]
        key = (d,side)
        if (key in by_arm or pair[side+"_id"]!=sid or pair[side+"_seq"]!=features[sid]["sequence"]
                or any(a[k]!=pair[k] for k in ("locus_id","chrom","strand","te","te24","tier","result"))
                or a["start"]!=pair[side+"_start"] or a["end"]!=pair[side+"_end"]
                or not 1<=int(a["start"])<=int(a["end"])<=lengths.get(a["chrom"],0)):
            raise ValueError((key,"07a 与 06c 的臂或参考不一致"))
        row = {k:a[k] for k in ARM_FIELDS}
        arm_hits = hits.get(key, [])
        ev = evidence(arm_hits, assessed)
        if str(ev["repeat_nt"]) != pair[side+"_TE_nt"]:
            raise ValueError((key,"与 05/06 的重复区间覆盖不符，请核对 GFF 和组装"))
        links.append(dict(**row,sequence_grade=features[sid]["sequence_grade"],
                          arm_grade=a["arm_grade"],locus_grade=a["locus_grade"],**ev))
        by_arm[key] = links[-1]
        details.extend(dict(**row,**h) for h in arm_hits)

    summary = []
    for d,p in pairs.items():
        x,y = by_arm[d,"5p"], by_arm[d,"3p"]
        both = hits.get((d,"5p"),[]) + hits.get((d,"3p"),[])
        info = {k:p[k] for k in ("duplex_id","locus_id","chrom","strand","tier","reasons","result",
                "dominant","guide_id","guide_homology","exact_n","placed_n","anchored_n","te","te24")}
        info["locus_grade"] = x["locus_grade"]
        info["local_only"] = int(local_only(p))
        for side,r in (("5p",x),("3p",y)):
            for field in ("sequence_id","sequence_grade","start","end","repeat_nt","te_nt","classes","families"):
                info[side+"_"+field] = r[field]
        info.update(status=status({h["group"] for h in both},assessed), groups=labels(both,"group"),
                    classes=labels(both,"label"),families=labels(both,"family"))
        summary.append(info)
    return links,details,summary


def main():
    out = new_folder("07d")
    gff, genome, families = references(Path("../03a"))
    pairs = indexed("../06/06c/duplex.tsv","duplex_id")
    original = indexed("../05/05b/duplex.tsv","duplex_id")
    if pairs.keys()!=original.keys() or any(pairs[d][k]!=v for d,r in original.items() for k,v in r.items()):
        raise ValueError("05b 与 06c 的坐标或来源证据不符")
    features = indexed("07a/mirna_sequences.tsv","sequence_id")
    arms = table("07a/mirna_loci.tsv")
    lengths = check_assembly(genome,arms,features)
    hits, counts = intersect(gff, lengths, arms, families) if gff else ({},Counter())
    links, details, duplexes = annotate(arms,pairs,features,hits,gff is not None,lengths)
    names = {k[0] for k in counts if k[0]}
    stats = dict(has_gff=bool(gff), library_families=len(families), gff_intervals=sum(counts.values()),
                 gff_families=len(names), matched_families=len(names & families.keys()),
                 unnamed_intervals=sum(n for k,n in counts.items() if not k[0]))
    scopes = {"all":duplexes, "local_only":[p for p in duplexes if p["local_only"]],
              "te24":[p for p in duplexes if p["te24"]=="1"]}
    groups = "te_overlap unknown_only simple_only other_only mixed unresolved_only no_overlap not_assessed".split()
    summary = []
    for name,rows in scopes.items():
        categories = Counter(p["status"] for p in rows)
        if set(categories)-set(groups):
            raise ValueError("未记录的分类")
        summary.append(dict(scope=name, pairs=len(rows), **{c:categories[c] for c in groups}))
    write(out/"reference.tsv",[stats])
    write(out/"families.tsv",[dict(family=k[0],label=k[1],group=k[2],source=k[3],gff_intervals=n)
          for k,n in sorted(counts.items())],"family label group source gff_intervals".split())
    write(out/"arms.tsv",links)
    write(out/"hits.tsv",details, ARM_FIELDS +
          "gff_line repeat_start repeat_end repeat_strand family label group source overlap_start overlap_end".split())
    write(out/"duplex.tsv",duplexes)
    write(out/"summary.tsv",summary)
    template = Path(__file__).with_name("repeat_report.html.in").read_text(encoding="utf-8")
    data = json.dumps(dict(pairs=duplexes,ref=stats), ensure_ascii=False,separators=(",",":"))
    with (out/"report.html").open("x",encoding="utf-8") as f:
        f.write(template.replace("__REPEATS__",data.replace("<",r"\u003c")))
    print(stats)
    for row in summary:
        print(row)
    print("07d 完成。已核对",len(links),"条臂，查看 07d/report.html 与 hits.tsv。")


if __name__ == "__main__":
    main()
