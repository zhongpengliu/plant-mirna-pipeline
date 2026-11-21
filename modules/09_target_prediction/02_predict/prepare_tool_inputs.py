#!/usr/bin/env python3
"""只更换工具内部编号并将 FASTA 折为每行 60 nt；不筛序列、不修改碱基。"""

import argparse
import csv
from errno import EEXIST, ENOTEMPTY
from pathlib import Path
from tempfile import TemporaryDirectory


def fasta(path):
    name, sequence, seen = None, [], set()
    with path.open() as handle:
        for line in handle:
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(sequence)
                name = line[1:].strip()
                if not name or any(c.isspace() for c in name) or name in seen:
                    raise SystemExit(f"FASTA 编号为空、重复或含空白：{path}，{name}")
                seen.add(name)
                sequence = []
            elif line.strip():
                if name is None:
                    raise SystemExit(f"序列缺少 FASTA 标题：{path}")
                sequence.append(line.strip())
    if name is not None:
        yield name, "".join(sequence)


def tool_inputs(source, out, verify=False):
    """生成兼容输入，或逐条核对已有输入与当前 09/01 完全一致。"""
    mode = "r" if verify else "w"
    if not verify:
        (out / "sequences").mkdir()
    mismatch = f"09/02 已有输入与 09/01 不一致或不完整，请先保留旧输入和结果：{out}"
    summary = []
    with (out / "id_map.tsv").open(mode, newline="") as handle:
        if verify:
            mapping = csv.reader(handle, delimiter="\t")

            def map_row(fields):
                if next(mapping, None) != list(fields):
                    raise ValueError(mismatch)
        else:
            map_row = csv.writer(handle, delimiter="\t", lineterminator="\n").writerow
        map_row(("sequence_type", "tool_id", "original_id", "length_nt"))
        for kind, prefix, alphabet in (("mature", "M", "ACGT"),
                                        ("transcripts", "T", "ACGTRYSWKMBDHVN")):
            count, longest = 0, 0
            with (out / "sequences" / f"{kind}.fa").open(mode) as output:
                for count, (name, sequence) in enumerate(fasta(source / f"{kind}.fa"), 1):
                    if not sequence or not set(sequence) <= set(alphabet):
                        raise SystemExit(f"空序列或不支持的碱基：{kind}，{name}")
                    # psRobot 的旧配对缓冲区较小：本项目保守限制成熟输入≤30 nt，非官方生物学阈值。
                    # 超限即停止；不能静默截短或跳过序列。
                    if ((kind == "mature" and len(sequence) > 30)
                            or (kind == "transcripts" and (len(sequence) >= 1_000_000 or count > 1_000_000))):
                        raise SystemExit(f"超过本项目 psRobot 输入限制：{kind}，{name}，{len(sequence)} nt；未截短或删除")
                    tool_id = f"{prefix}{count:06d}"
                    record = f">{tool_id}\n" + "".join(
                        sequence[start:start + 60] + "\n" for start in range(0, len(sequence), 60))
                    if verify:
                        if output.read(len(record)) != record:
                            raise ValueError(mismatch)
                    else:
                        output.write(record)
                    map_row((kind, tool_id, name, str(len(sequence))))
                    longest = max(longest, len(sequence))
                if verify and output.read(1):
                    raise ValueError(mismatch)
            if not count:
                raise SystemExit(f"FASTA 为空：{source / (kind + '.fa')}")
            summary.extend(((kind + "_count", count), (kind + "_max_nt", longest)))
        if verify and next(mapping, None) is not None:
            raise ValueError(mismatch)
    summary_text = "metric\tvalue\n" + "".join(f"{key}\t{value}\n" for key, value in summary)
    if verify:
        if (out / "SUMMARY.tsv").read_text() != summary_text:
            raise ValueError(mismatch)
    else:
        (out / "SUMMARY.tsv").write_text(summary_text)
    return summary


def prepare(source, out):
    if out.exists() or out.is_symlink():
        summary = tool_inputs(source, out, verify=True)
    else:
        with TemporaryDirectory(prefix=".inputs.", dir=out.parent) as temporary:
            staged = Path(temporary) / "inputs"
            staged.mkdir()
            summary = tool_inputs(source, staged)
            try:
                staged.rename(out)
            except OSError as error:
                if error.errno not in (EEXIST, ENOTEMPTY):
                    raise
                summary = tool_inputs(source, out, verify=True)
    print("工具输入：" + "；".join(f"{key}={value}" for key, value in summary), flush=True)
    print(f"仅更换内部编号和换行格式；原编号见 {out / 'id_map.tsv'}", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source-dir", type=Path, required=True)
    parser.add_argument("--outdir", type=Path, required=True)
    args = parser.parse_args()
    try:
        prepare(args.source_dir.resolve(), args.outdir.absolute())
    except (OSError, ValueError) as error:
        parser.exit(1, f"09/02 输入准备停止：{error}\n")
