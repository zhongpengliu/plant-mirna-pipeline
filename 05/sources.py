"""05a 仅用 04 的 all 组。恢复原始前体，核实两臂，给精确组合编号。"""
from collections import defaultdict
from pathlib import Path
import re

from records import DISCOVERY, REFERENCE, PAIR_FIELDS, Genome, arm, dna, pair, table, write
from readers import p2coords


def fasta(path):
    """04 锁定版本的两种前体 FASTA，标题第一列作键。"""
    records = {}
    with path.open() as data:
        for line in data:
            if line.startswith(">"):
                name = line[1:].split()[0]
                if name in records:
                    raise ValueError(("前体名称重复", name))
                records[name] = ""
            elif line.strip():
                records[name] += dna(line)
    return records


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
    out = Path("05a")
    if out.exists():
        raise FileExistsError(out)
    folder = DISCOVERY/"predictions/all"
    samples = [r["sample"] for r in table(folder/"libraries.tsv")]
    rows = list(table(folder/"calls.tsv"))
    raw = raw_precursors(samples)
    mirador = fasta(DISCOVERY/"mirador/all/run/precursors.fa")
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
    genome.file.close()

    expected = {pair(r, "left", "right"): set(r["all"].split(","))
                for r in table(DISCOVERY/"comparison/duplex.tsv") if r["all"]}
    if {p: {r[0] for r in items} for p, items in groups.items()} != expected:
        raise ValueError("与 04 主分析的双臂或支持软件不符")
    result = []
    for n, p in enumerate(sorted(groups), 1):
        for record in sorted(groups[p]):
            result.append([f"R{len(result)+1:06d}", f"D{n:05d}", *p.fields(), *record])
    out.mkdir()
    write(out/"sources.tsv", "source_id duplex_id "+PAIR_FIELDS+
          " tool library original_id primary_arm pre_start pre_end pre_seq coordinate_basis", result)
    if unpaired:
        write(out/"unpaired.tsv", list(rows[0]), unpaired)
    print("文库", len(samples), "原生记录", len(rows), "已核验", len(result),
          "缺另一臂另存", len(unpaired), "精确双臂", len(groups))


if __name__ == "__main__":
    main()
