"""05a 仅用 04 的 all 组。恢复原始前体，核实两臂，给精确组合编号。"""
import argparse
import csv
from shutil import copyfile
from collections import defaultdict
import filecmp
from pathlib import Path
import re

from records import DISCOVERY, REFERENCE, PAIR_FIELDS, Genome, arm, dna, pair, table, write
from readers import fasta, p2coords


def mirador_names(path, shared=None):
    """以注释前所有非名称列做精确键。末尾新增的分类说明可含逗号。"""
    records = {}
    with path.open(newline="") as data:
        rows = csv.reader(data, strict=True)
        header = next(rows, [])
        if shared is None:
            shared = header
        required = {"Chr", "Strand", "miR Position", "miR Sequence", "Star Position", "Star Sequence"}
        if (header[:len(shared)] != shared or shared[:1] != ["miR Name"]
                or not required.issubset(shared) or len(set(shared)) != len(shared)):
            raise ValueError(("miRador 公共表头不符", path))
        for row in rows:
            if len(row) < len(header) or (len(header) == len(shared) and len(row) != len(header)):
                raise ValueError(("miRador 列数异常", path, rows.line_num))
            name, key = row[0], tuple(row[1:len(shared)])
            if not re.fullmatch(r"\S+", name) or key in records:
                raise ValueError(("miRador 编号无效或记录不能唯一对应", path, name))
            records[key] = name
    if len(set(records.values())) != len(records):
        raise ValueError(("miRador 编号重复", path))
    return shared, records


def mirador_precursors(folder, names):
    """返回 04 最终编号对应的原始前体和追溯表，不修改作者文件。"""
    raw = fasta(folder/"precursors.fa")
    before = folder/"preAnnotatedCandidates.csv"
    if len(names) != len(set(names)):
        raise ValueError("04 的 miRador 编号重复")
    if before.exists() or before.is_symlink():
        columns, initial = mirador_names(before)
        _, final = mirador_names(folder/"finalAnnotatedCandidates.csv", columns)
        if (set(raw) != set(initial.values()) or set(final.values()) != set(names)
                or not final.keys() <= initial.keys()):
            raise ValueError("miRador 的前体、注释前后表和 04 记录不能一一对应")
        original = {name: initial[key] for key, name in final.items()}
        basis = "shared_fields"
    else:
        # 兼容只有原始同名 FASTA 的旧输入，不按家族名或相似序列猜测。
        if not set(names) <= set(raw):
            raise ValueError("miRador 已更名但缺少 preAnnotatedCandidates.csv")
        original = {name: name for name in names}
        basis = "exact_id"
    if any(name in raw and name != old for name, old in original.items()):
        raise ValueError("miRador 新编号与另一原始前体冲突")
    mapping = [(name, old, basis) for name, old in sorted(original.items())]
    return {name: raw[old] for name, old in original.items()}, mapping


def raw_precursors(libraries):
    # 文件中已带区间的三个预测器。原始编号的作用域为工具和文库。
    data = {}
    def add(tool, library, name, chrom, strand, a, b, seq):
        key = (tool, library, name)
        if key in data:
            raise ValueError(("同一工具、样本内的前体 ID 冲突", key))
        data[key] = (chrom, strand, int(a), int(b), dna(seq))

    short = DISCOVERY/"shortstack/all/run/mir.fasta"
    for title, seq in (fasta(short) if short.exists() else {}).items():
        name, chrom, a, b, strand = re.fullmatch(r"(.+)::(.+):(\d+)-(\d+)\(([+-])\)", title).groups()
        if not name.endswith((".mature", ".star")):
            add("ShortStack", "", name, chrom, strand, a, b, seq)

    gff = DISCOVERY/"srnaminer/all/run/miRNA_identification/miRNA.gff3"
    with gff.open() as lines:
        for line in lines:
            if line.startswith("#") or not line.strip():
                continue
            chrom, _, kind, a, b, _, strand, _, attrs = line.strip().split("\t")
            if kind == "miRNA_primary_transcript":
                tags = dict(x.split("=", 1) for x in attrs.split(";") if x)
                add("sRNAminer", "", tags["ID"], chrom, strand, a, b, tags["seq"])

    for sample in libraries:
        stem = sample+"_trimmed"
        path = DISCOVERY/"mirdp2"/sample/stem/(stem+"_filter_P_prediction")
        with path.open() as lines:
            for line in lines:
                chrom, strand, read, name, _, pre_pos, _, seq = line.rstrip("\n").split("\t")
                # 只换算原生 1.1.4 文件的前体坐标，不再平移 04 已核验的臂。
                a, b = p2coords(pre_pos, strand)
                add("miRDeep-P2", sample, name+"/"+read, chrom, strand, a, b, seq)
    return data


def mirador_interval(p, raw, genome):
    """miRador 的前体按基因组正向给出。用两条臂共同定位，再比对完整前体。"""
    seq = raw if p.strand == "+" else raw.translate(str.maketrans("ACGT", "TGCA"))[::-1]
    choices = []
    for hit in re.finditer("(?="+re.escape(p.p5.seq)+")", seq):
        i = hit.start()
        start = p.p5.start-i if p.strand == "+" else p.p5.end+i-len(seq)+1
        end = start+len(seq)-1
        j = p.p3.start-start if p.strand == "+" else end-p.p3.end
        if j < 0 or seq[j:j+len(p.p3.seq)] != p.p3.seq:
            continue
        if 1 <= start <= end <= genome.index[p.chrom][0]:
            if genome.get(p.chrom, p.strand, start, end) == seq:
                choices.append((p.chrom, p.strand, start, end, seq))
    if len(choices) != 1:
        raise ValueError(("miRador 前体定位不唯一或与参考不符", p, len(choices)))
    return choices[0]


def verify(p, raw, genome):
    chrom, strand, a, b, seq = raw
    if (chrom, strand) != p[:2] or genome.get(chrom, strand, a, b) != seq:
        raise ValueError(("前体与参考不符", p, a, b))
    for x in (p.p5, p.p3):
        i = x.start-a if strand == "+" else b-x.end
        if not (a <= x.start <= x.end <= b and x.end-x.start+1 == len(x.seq)
                and seq[i:i+len(x.seq)] == x.seq):
            raise ValueError(("候选臂与前体不符", p, x, a, b))


def main():
    parser = argparse.ArgumentParser(description="先核对四软件并集，再按需加入 04 的本物种参考。")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--reference", action="store_true", help="读取 04/reference 的候选及全体参考计数")
    mode.add_argument("--prediction-only", action="store_true", help="明确选择四软件对照")
    args = parser.parse_args()
    out = Path("05a")
    if out.exists():
        raise FileExistsError(out)
    ref = DISCOVERY/"reference"
    if not args.reference and not args.prediction_only and (ref.exists() or ref.is_symlink()):
        raise ValueError("发现 04/reference，请选择 --reference 或 --prediction-only，避免忽略参考输入")
    # 04 链接了 03a 的组装并复制了索引。等长的不同版本也不能混用。
    inputs = DISCOVERY / "inputs"
    if (not (inputs/"genome.fa").samefile(REFERENCE/"genome.fa")
            or not filecmp.cmp(inputs/"genome.fa.fai", REFERENCE/"genome.fa.fai", shallow=False)):
        raise ValueError("04 使用的基因组或 FASTA 索引与 03a 不一致")
    folder = DISCOVERY/"predictions/all"
    samples = [r["sample"] for r in table(folder/"libraries.tsv")]
    rows = list(table(folder/"calls.tsv"))
    raw = raw_precursors(samples)
    mirador, links = mirador_precursors(DISCOVERY/"mirador/all/run",
                                       [r["id"] for r in rows if r["tool"] == "miRador"])
    genome = Genome(REFERENCE/"genome.fa")
    groups, unpaired = defaultdict(list), []
    for r in rows:
        if not r["second_seq"]:
            unpaired.append(list(r.values()))
            continue
        p = pair(r, "first", "second")
        tool, lib, name = r["tool"], r["library"], r["id"]
        if tool == "miRador":
            pre = mirador_interval(p, mirador[name], genome)
            basis = "two_arm_anchor"
        else:
            pre = raw[tool, lib, name]
            basis = "P2_1.1.4" if tool == "miRDeep-P2" else "reported"
        verify(p, pre, genome)
        first = "5p" if arm(r, "first") == p.p5 else "3p"
        groups[p].append((tool, lib, name, first, *pre[2:], basis))
    expected = {pair(r, "left", "right"): set(r["all"].split(","))
                for r in table(DISCOVERY/"comparison/duplex.tsv") if r["all"]}
    if {p: {r[0] for r in items} for p, items in groups.items()} != expected:
        raise ValueError("与 04 主分析的双臂或支持软件不符")
    predicted = len(groups)
    if args.reference:
        from reference_join import add_reference
        panel = add_reference(groups,genome,verify,samples)
    genome.file.close()
    result = []
    for n, p in enumerate(sorted(groups), 1):
        for record in sorted(groups[p]):
            result.append([f"R{len(result)+1:06d}", f"D{n:05d}", *p.fields(), *record])
            if args.reference:
                result[-1].append("prediction" if record[0] else "reference")
    out.mkdir()
    if args.reference:
        copyfile(panel,out/"reference.tsv")
        for name in ("scope.tsv","scope_records.tsv"):
            copyfile(panel.parent/name,out/("reference_"+name))
        print("四软件精确双臂", predicted, "参考净新增", len(groups)-predicted)
    write(out/"mirador_ids.tsv", "final_id precursor_id basis", links)
    write(out/"sources.tsv", "source_id duplex_id "+PAIR_FIELDS+
          " tool library original_id primary_arm pre_start pre_end pre_seq coordinate_basis"+
          (" source_type" if args.reference else ""), result)
    if unpaired:
        write(out/"unpaired.tsv", list(rows[0]), unpaired)
    print("文库", len(samples), "原生记录", len(rows), "已核验", len(rows)-len(unpaired),
          "缺另一臂另存", len(unpaired), "精确双臂", len(groups))


if __name__ == "__main__":
    main()
