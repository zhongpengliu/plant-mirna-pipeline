"""给每种已观察完整序列添加并列来源。每列样本计数只来自 counts.tsv。"""
from array import array
from collections import defaultdict
from pathlib import Path
import gzip
import re

from evidence import DB, fasta, join, references, revcomp, table, write_table

FIELDS = ("mature_id star_id forward_sources reverse_sources forward_features reverse_features "
          "cp_plus cp_minus genome_plus genome_minus genome_loci te_any_loci te_full_loci").split()


def rna_hits(path, lengths):
    models, families, plastid = references()
    # 每个 ID 保留正反来源、分型与叶绿体基因组两条链上的位置数。
    data = defaultdict(lambda: [set(), set(), set(), set(), 0, 0])
    with path.open() as hits:
        for line in hits:
            key, strand, target, offset = line.split()
            key = int(key)
            if not 0 < key < len(lengths) or strand not in {"+", "-"}:
                raise ValueError(line)
            r = data[key]
            side = int(strand == "-")
            if target == plastid:
                r[4 + side] += 1
            elif offset == ".":
                r[side].update(families[a] for a in target.split(","))
            else:
                left = int(offset) + 1
                for model in models[target]:
                    r[side].add(model.library)
                    r[side + 2].add(model.describe(left, left + lengths[key] - 1))
    return data, plastid


def loci(seq, plus, minus, any_te, full_te):
    # 回文序列可在同一坐标以两个方向报告。方向两列照录，位置只计一次。
    double = plus and plus == minus and seq == revcomp(seq)
    n = plus if double else plus + minus
    if any_te == full_te == "NA":
        return n, None, None
    a, b = int(any_te), int(full_te)
    if not 0 <= b <= a <= plus + minus or (double and (a % 2 or b % 2)):
        raise ValueError(f"TE 位置数异常 {seq}")
    return (n, a // 2, b // 2) if double else (n, a, b)


def metrics(n, any_te, full_te, mature, star, forward, reverse, features, cp):
    yield "clean"
    if n:
        yield "genome"
        yield "genome_single" if n == 1 else "genome_multi"
    else:
        yield "no_genome"
    if any_te:
        yield "TE_any"
        if any_te < n:
            yield "TE_and_outside"
        if full_te == n:
            yield "TE_full_at_all_loci"
    if cp:
        yield "plastid"
        if n:
            yield "nuclear_and_plastid"
    if mature:
        yield "mature_exact"
    if star:
        yield "star_exact"
    if forward:
        yield "nc_forward"
        for name in {s.split("/")[0] if "/RF" not in s else "Rfam_" + s.split("/")[0]
                     for s in forward}:
            yield name
        if any(":CCA" in s for s in features):
            yield "tRNA_with_added_CCA"
        if any(":splice" in s for s in features):
            yield "tRNA_splice"
    if reverse:
        yield "nc_reverse"
        if not forward:
            yield "nc_reverse_only"
    if forward or reverse:
        yield "nc_either"
        if mature:
            yield "mature_nc_shared"
            if not any("/RF" in s for s in forward | reverse):
                yield "mature_nc_added"
    if not (n or cp or mature or star or forward or reverse):
        yield "no_exact_reference"


def check_log(path, distinct, mapped, hits):
    text = path.read_text()
    expected = [int(re.search(pattern, text).group(1)) for pattern in
                (r"reads processed: (\d+)", r"reads with at least one alignment: (\d+)")]
    count = re.search(r"Reported (\d+) alignments?", text)
    expected.append(int(count.group(1)) if count else 0)
    if expected != [distinct, mapped, hits]:
        raise ValueError(f"{path} 报告与解析结果不符 {expected} / {distinct, mapped, hits}")


def run(out):
    samples = list(table("counts/samples.tsv"))
    names = [r["sample"] for r in samples]
    if (not names or len(names) != len(set(names))
            or set(names).intersection({"ALL", "id", "sequence", "length", *FIELDS})):
        raise ValueError("计数表样本为空、重复或与注释字段重名")
    sizes = array("I", [0])
    with open("counts/counts.tsv") as rows:
        next(rows)
        for line in rows:
            sizes.append(len(line.split("\t", 2)[1]))
    data, plastid = rna_hits(Path("families/hits.tsv"), sizes)
    total = int(Path("families/total.log").read_text().splitlines()[-1].split()[0])
    check_log(Path("ncrna/bowtie.log"), len(sizes)-1, len(data), total)
    print("RNA / plastid mapped", len(data), flush=True)
    mature = {s: key for key, s in fasta(DB / "miRNA/mature.fa")}
    stars = {s: key for key, s in fasta(DB / "miRNA/star.fa")}
    # 第 0 列为全批。不同序列数按全批并集计，reads 按各样本累加。
    distinct = defaultdict(lambda: [0] * (len(names) + 1))
    reads = defaultdict(lambda: [0] * (len(names) + 1))
    out.mkdir()
    genome_hits = 0
    empty = [set(), set(), set(), set(), 0, 0]
    with open("counts/counts.tsv") as counts, open("positions/genome.tsv") as genome, \
            gzip.open(out / "sources.tsv.gz", "xt", compresslevel=2) as dest, \
            (out / "miRNA_matches.tsv").open("x") as subset:
        if next(counts).rstrip().split("\t") != ["id", "sequence"] + names:
            raise ValueError("计数表样本顺序不符")
        next(genome)
        header = "\t".join(["id", "sequence", "length", *FIELDS, *names]) + "\n"
        dest.write(header)
        subset.write(header)
        for key, (line, row) in enumerate(zip(counts, genome, strict=True), 1):
            idx, seq, numbers = line.rstrip().split("\t", 2)
            other, p, m, a, b = row.split()
            if idx != other or int(idx) != key:
                raise ValueError(f"序列编号不符 {idx} / {other}")
            plus, minus = int(p), int(m)
            genome_hits += plus + minus
            n, any_te, full_te = loci(seq, plus, minus, a, b)
            fwd, rev, fdetail, rdetail, cp1, cp2 = data.get(key, empty)
            mid, sid = mature.get(seq, ""), stars.get(seq, "")
            flags = metrics(n, any_te, full_te, mid, sid, fwd, rev, fdetail, cp1+cp2)
            values = list(map(int, numbers.split("\t")))
            nonzero = [(i, v) for i, v in enumerate(values, 1) if v]
            if not nonzero or len(values) != len(names) or min(values) < 0:
                raise ValueError(f"计数异常 {idx}")
            for flag in flags:
                d, r = distinct[flag], reads[flag]
                d[0] += 1
                for i, v in nonzero:
                    d[i] += 1
                    r[i] += v
                    r[0] += v
            fields = [idx, seq, str(len(seq)), mid, sid, join(fwd), join(rev), join(fdetail),
                      join(rdetail), str(cp1) if plastid else "NA", str(cp2) if plastid else "NA",
                      p, m, str(n), a if any_te is None else str(any_te),
                      b if full_te is None else str(full_te), numbers]
            record = "\t".join(fields) + "\n"
            dest.write(record)
            if mid or sid:
                subset.write(record)
            if key % 2000000 == 0:
                print(key, "sequences", flush=True)

    check_log(Path("genome/bowtie.log"), distinct["clean"][0], distinct["genome"][0], genome_hits)
    for i, sample in enumerate(samples, 1):
        if (reads["clean"][i], distinct["clean"][i]) != (int(sample["clean"]), int(sample["distinct"])):
            raise ValueError(f'汇总复核不符 {sample["sample"]}')
    write_table(out / "summary.tsv", "sample metric distinct reads pct_of_clean",
                ((name, flag, distinct[flag][i], reads[flag][i],
                  f'{100 * reads[flag][i] / reads["clean"][i]:.6f}')
                 for i, name in enumerate(["ALL", *names]) for flag in sorted(reads)))
    print("distinct", distinct["clean"][0], "reads", reads["clean"][0])


if __name__ == "__main__":
    run(Path("annotation"))
