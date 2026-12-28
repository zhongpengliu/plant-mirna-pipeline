"""四个预测器的原始输出。统一正向参考坐标为 1-based 闭区间，序列按转录方向。"""
import csv
import re
from collections import defaultdict
from pathlib import Path
from typing import NamedTuple


def table(path, sep="\t"):
    with Path(path).open(newline="") as handle:
        yield from csv.DictReader(handle, delimiter=sep)


def dna(text):
    return text.strip().upper().replace("U", "T")


class Arm(NamedTuple):
    start: int
    end: int
    seq: str


class Call(NamedTuple):
    tool: str
    library: str
    name: str
    chrom: str
    strand: str
    first: Arm
    second: Arm | None

    def arms(self):
        return (self.first, self.second) if self.second else (self.first,)

    def site(self, arm):
        return (self.chrom, self.strand, *arm)

    def duplex(self):
        # 只作同一对精确臂的比较，允许两工具选中不同主臂。
        return (self.chrom, self.strand, *sorted(self.arms()))


class Genome:
    """从 03a FASTA 按 .fai 取短区间。只读，不生成索引。"""
    def __init__(self, fasta):
        with open(str(fasta) + ".fai") as f:
            self.index = {p[0]: tuple(map(int, p[1:5])) for p in map(str.split, f)}
        self.file = open(fasta, "rb")

    def get(self, chrom, strand, start, end):
        size, offset, bases, width = self.index[chrom]
        if strand not in "+-" or not (1 <= start <= end <= size):
            raise ValueError((chrom, strand, start, end))

        def pos(i):
            return offset + i // bases * width + i % bases

        self.file.seek(pos(start-1))
        seq = self.file.read(pos(end-1) + 1 - pos(start-1)).decode()
        seq = "".join(seq.split()).upper()
        return seq if strand == "+" else seq.translate(str.maketrans("ACGT", "TGCA"))[::-1]

    def verify(self, call):
        for a in call.arms():
            found = self.get(call.chrom, call.strand, a.start, a.end)
            if found != a.seq or not a.seq:
                raise ValueError(("基因组序列不符", call, a, found))


def fasta(path):
    """按 FASTA 记录读前体或臂。标题首字段作键，序列可换行。"""
    records = {}
    name = None
    with path.open() as data:
        for line in data:
            if line.startswith(">"):
                fields = line[1:].split()
                if not fields or fields[0] in records:
                    raise ValueError(("FASTA 编号为空或重复", path, fields[:1]))
                name = fields[0]
                records[name] = ""
            elif line.strip():
                if name is None or not re.fullmatch("[ACGTRYSWKMBDHVN]+", dna(line)):
                    raise ValueError(("FASTA 序列行无效", path, name))
                records[name] += dna(line)
    if any(not seq for seq in records.values()):
        raise ValueError(("FASTA 记录缺失序列", path))
    return records


def shortstack(run):
    # 只读 ShortStack 报为 Y 的发夹。核对其成熟臂和另一臂在原 FASTA 中的坐标。
    names = [r["Name"] for r in table(run/"Results.txt") if r["MIRNA"] == "Y"]
    ids = set(names)
    if len(ids) != len(names) or not all(ids):
        raise ValueError(("ShortStack Y 簇编号为空或重复", run))
    if not ids and not (run/"mir.fasta").exists():
        return
    arms = {}
    pattern = re.compile(r"(.+)::(.+):(\d+)-(\d+)\(([+-])\)")
    for title, seq in fasta(run/"mir.fasta").items():
        match = pattern.fullmatch(title)
        if not match:
            raise ValueError(("ShortStack FASTA 标题无效", title))
        label, chrom, left, right, strand = match.groups()
        if label in arms or int(left) < 1 or len(seq) != int(right)-int(left)+1:
            raise ValueError(("ShortStack 编号重复或区间长度不符", title))
        arms[label] = (chrom, strand, Arm(int(left), int(right), seq))
    if set(arms) != {i+s for i in ids for s in ("", ".mature", ".star")}:
        raise ValueError(f"ShortStack 簇编号和 FASTA 不同。{run}")
    for name in sorted(ids):
        chrom, strand, _ = arms[name]
        if any(arms[name+s][:2] != (chrom, strand) for s in (".mature", ".star")):
            raise ValueError(name)
        yield Call("ShortStack", "", name, chrom, strand, arms[name+".mature"][2],
                   arms[name+".star"][2])


def mirador(run):
    # 该版本对同一双臂通常输出两行，互为 miR 和 Star。两行都保留。
    rows = list(table(run/"finalAnnotatedCandidates.csv", ","))
    count = re.search(r"Total miRNAs predicted:\s*(\d+)", (run/"summary.txt").read_text())
    if not count or int(count[1]) != len(rows):
        raise ValueError(f"miRador 摘要与表行数不符。{run}")
    for row in rows:
        def arm(part):
            start = int(row[part+" Position"])
            seq = dna(row[part+" Sequence"])
            return Arm(start, start+len(seq)-1, seq)
        yield Call("miRador", "", row["miR Name"], row["Chr"],
                   {"w": "+", "c": "-"}[row["Strand"]], arm("miR"), arm("Star"))


def srnaminer(run):
    raw = run/"miRNA_identification"
    ending = "miRNAminer Step 8: Establishing a GFF file [Finish]"
    if ending not in (raw/"miRNA_identification.log").read_text():
        raise ValueError(f"sRNAminer 未完成。{raw}")
    arms = {}
    with (raw/"miRNA.gff3").open() as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            chrom, _, kind, left, right, _, strand, _, attrs = line.strip().split("\t")
            if kind == "miRNA":
                tags = dict(kv.split("=", 1) for kv in attrs.split(";") if kv)
                key = (tags["Parent"], tags["ID"].rsplit("-", 1)[1])
                if key in arms:
                    raise ValueError(("重复 GFF 臂", key))
                arms[key] = chrom, strand, Arm(int(left), int(right), dna(tags["seq"]))
    for row in table(raw/"merged.miRNA.list.anno.rename.xls"):
        name = row["miRNA_ID"] + "-" + row["Flag"]

        def arm(role):
            label = dna(row[role+"_Seq"])
            if role == "Star" and label in {"", "NA", "-", "."}:
                return None
            chrom, strand, a = arms.pop((name, role.lower()))
            if (chrom, strand, a.seq) != (row["Chr_ID"], row["Strand"], label):
                raise ValueError(("sRNAminer 表与 GFF 臂不一致", name, a, label))
            return a
        yield Call("sRNAminer", "", name, row["Chr_ID"], row["Strand"], arm("Mature"), arm("Star"))
    if arms:
        raise ValueError(("sRNAminer GFF 中有未对应的臂", next(iter(arms))))


def p2_records(path):
    record = {}
    with path.open() as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            key = fields[0].strip()
            if key == "score_star" and record:
                yield record
                record = {}
            if len(fields) == 2:
                record[key] = fields[1].strip()
    if record:
        yield record


def p2coords(text, strand):
    # 仅限当前锁定的 miRDeep-P2 1.1.4。沿用已验证的链特异偏移，另用 FASTA 逐条核查。
    delta = {"+": -1, "-": 2}[strand]
    low, high = map(int, text.split(".."))
    return low + delta, high + delta


def mirdp2(run, sample, genome):
    stem = sample + "_trimmed"
    folder = run / stem
    if "end..." not in (folder/"progress_log").read_text().splitlines():
        raise ValueError(f"miRDeep-P2 未正常结束。{sample}")
    # 用最终表四个字段定位同一预测块，只恢复该块软件推断的另一臂。
    lookup = defaultdict(set)
    for r in p2_records(folder/(stem+"_predictions")):
        key = (r["pri_id"], r["mature_query"], dna(r["mature_seq"]), dna(r["pre_seq"]))
        lookup[key].add((r["mature_arm"], dna(r["loop_seq"]), dna(r["star_seq"])))
    with (folder/(stem+"_filter_P_prediction")).open() as handle:
        for line in handle:
            chrom, strand, read, name, mpos, ppos, mature, pre = line.rstrip("\n").split("\t")
            mature, pre = dna(mature), dna(pre)
            options = lookup[(name, read, mature, pre)]
            if len(options) != 1:
                raise ValueError(("双臂不能唯一确定", sample, name, options))
            order, loop, other = next(iter(options))
            left, right = p2coords(ppos, strand)
            if genome.get(chrom, strand, left, right) != pre:
                raise ValueError(("前体与参考不一致", sample, name))
            parts = {"first": (mature, other), "second": (other, mature)}[order]
            if not loop or not other or loop.join(parts) != pre:
                raise ValueError(("双臂与前体不一致", sample, name))
            a, b = parts if strand == "+" else parts[::-1]
            arms = (Arm(left, left+len(a)-1, a), Arm(right-len(b)+1, right, b))
            if (order == "first") != (strand == "+"):
                arms = arms[::-1]
            if arms[0][:2] != p2coords(mpos, strand):
                raise ValueError(("成熟臂坐标不一致", sample, name))
            yield Call("miRDeep-P2", sample, name+"/"+read, chrom, strand, *arms)
