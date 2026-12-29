"""汇总单次候选发现并校验每条臂，不做跨工具合并或分级。"""
import argparse
import csv
from pathlib import Path

from cohort import cohort, samples, select
from check_structures import check_structures
from readers import Arm, Call, Genome, mirdp2, mirador, shortstack, srnaminer, table

TOOLS = ("ShortStack", "miRador", "miRDeep-P2", "sRNAminer")


def write(path, fields, rows):
    with path.open("x", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(fields.split() if isinstance(fields, str) else fields)
        writer.writerows(rows)


def get_calls(folder, libraries, genome, historical):
    base = historical or Path(".")
    for tool, reader in (("shortstack", shortstack), ("mirador", mirador), ("srnaminer", srnaminer)):
        branch = base/tool/("results" if historical else folder)
        if not historical and (branch/"libraries.txt").read_text().splitlines() != libraries:
            raise ValueError(f"{tool} 的样本清单或顺序不一致。{folder}")
        yield from reader(branch/"run")
    # miRDeep-P2 逐库独立运行。留一组合从相同的单库结果重新取并集。
    for sample in libraries:
        output = base/"mirdp2"/("results/run" if historical else sample)
        yield from mirdp2(output, sample, genome)


def save_calls(out, calls):
    fields = "tool library id chrom strand first_start first_end first_seq second_start second_end second_seq"
    write(out/"calls.tsv", fields, ((*c[:5], *c.first, *(c.second or ("", "", ""))) for c in calls))
    stats = []
    for tool in TOOLS:
        group = [c for c in calls if c.tool == tool]
        stats.append([tool, len(group), len({c.first.seq for c in group}),
                      len({c.site(c.first) for c in group}),
                      len({c.duplex() for c in group if c.second}),
                      len({a.seq for c in group for a in c.arms()}),
                      len({c.site(a) for c in group for a in c.arms()}),
                      sum(c.second is None for c in group)])
        print(*stats[-1])
    write(out/"counts.tsv", "tool native_rows first_sequences first_sites exact_duplexes "
          "arm_sequences arm_sites missing_second_rows", stats)


def read_calls(folder):
    for r in table(Path("predictions")/folder/"calls.tsv"):
        def arm(which):
            return Arm(int(r[which+"_start"]), int(r[which+"_end"]), r[which+"_seq"])
        yield Call(r["tool"], r["library"], r["id"], r["chrom"], r["strand"], arm("first"),
                   arm("second") if r["second_seq"] else None)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--omit", help="与联合预测一致的排除样本")
    group.add_argument("--legacy", type=Path, help="旧版 04_discovery 目录，仅作同物种历史对照")
    args = parser.parse_args()
    libs = select(samples(), args.omit)
    folder = "legacy" if args.legacy else cohort(args.omit)
    out = Path("predictions") / folder
    if out.exists():
        raise FileExistsError(out)
    # 独立提交汇总时重新读原图，防止上次出图失败或文件后来丢失。旧版目录仅作历史比较。
    if not args.legacy:
        check_structures(Path("shortstack") / folder / "run")
    expected = {r["sample"]: int(r["clean"]) for r in table("inputs/samples.tsv")}
    if args.legacy:
        clean = args.legacy.parent/"02_trim_clean/results/clean_stats.tsv"
        expected = {Path(r["file"]).name.removesuffix("_trimmed.fq.gz"): int(r["num_seqs"])
                    for r in table(clean)}
        if sorted(expected) != sorted(libs):
            raise ValueError("历史结果与当前批次的样本名不同")
    for sample in libs:
        run = args.legacy/"mirdp2/results/run" if args.legacy else Path("mirdp2")/sample
        stem = sample + "_trimmed"
        if int((run/stem/(stem+".total_reads")).read_text()) != expected[sample]:
            raise ValueError(f"{sample} 的文库计数不一致")
    genome = Genome("inputs/genome.fa")
    calls = list(get_calls(folder, libs, genome, args.legacy))
    for call in calls:
        genome.verify(call)
    genome.file.close()
    print(folder, "libraries", len(libs), "verified arms", sum(len(c.arms()) for c in calls))
    out.mkdir(parents=True)
    write(out/"libraries.tsv", "sample clean", ((s, expected[s]) for s in libs))
    save_calls(out, calls)


if __name__ == "__main__":
    main()
