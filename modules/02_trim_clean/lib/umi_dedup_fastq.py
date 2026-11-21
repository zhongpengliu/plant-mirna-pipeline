#!/usr/bin/env python3
"""比对前的 UMI 去重：同一 UMI + 同一插入序列只保留第一次出现的 read（确定性，保持输入顺序）。

UMI 用 --pattern 指定的正则从 read ID 中取（第一个捕获组）；正则由 02 按 01b 结论传入
（umi_in_header：json 的 structure.umi.header_patterns；qiaseq_umi：umi_tools extract 追加的 _UMI），
本脚本不内置第二份正则。任何一条 read 取不到 UMI 即停止，不把无 UMI 的 reads 静默当作独立分子。
umi_tools dedup 需要比对后的 BAM，不适用于 02 的 FASTQ 阶段，因此这里做精确去重。

  python3 umi_dedup_fastq.py --input in.fq.gz --output out.fq.gz --stats stats.tsv \
      --pattern REGEX [--pattern REGEX ...]     # 至少一个；第一个捕获组为 UMI，按顺序尝试
"""
import argparse
import gzip
import re
import sys


def open_any(path, mode):
    if path.endswith(".gz"):
        return gzip.open(path, mode + "t", compresslevel=6) if "w" in mode else gzip.open(path, mode + "t")
    return open(path, mode)


def dedup(input_path, output_path, patterns):
    if not patterns:
        raise ValueError("至少需要一个 UMI 正则（--pattern）")
    compiled = [re.compile(p) for p in patterns]
    seen = set()
    total = kept = 0
    umi_lengths = set()
    with open_any(input_path, "r") as src, open_any(output_path, "w") as dst:
        while True:
            header = src.readline()
            if not header:
                break
            seq, plus, qual = src.readline(), src.readline(), src.readline()
            if not header.startswith("@") or not plus.startswith("+") or not qual:
                raise ValueError(f"{input_path} 第 {total * 4 + 1} 行附近不是合法 FASTQ")
            total += 1
            umi = None
            for pattern in compiled:
                m = pattern.search(header[1:].rstrip("\n"))
                if m:
                    umi = m.group(1)
                    break
            if umi is None:
                raise ValueError(f"第 {total} 条 read 的 ID 中找不到 UMI：{header.strip()}")
            umi_lengths.add(len(umi))
            key = (umi, seq.rstrip("\n"))
            if key in seen:
                continue
            seen.add(key)
            kept += 1
            dst.write(header + seq + plus + qual)
    return {"reads_in": total, "reads_out": kept, "duplicates_removed": total - kept,
            "duplicate_fraction": round((total - kept) / total, 6) if total else 0.0,
            "umi_lengths": ",".join(str(x) for x in sorted(umi_lengths)) or "NA"}


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--input", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--stats")
    parser.add_argument("--pattern", action="append", required=True)
    args = parser.parse_args()
    try:
        stats = dedup(args.input, args.output, args.pattern)
    except (OSError, ValueError) as error:
        sys.exit(f"UMI 去重停止：{error}")
    line = "\t".join(str(stats[k]) for k in stats)
    if args.stats:
        with open(args.stats, "w") as out:
            out.write("\t".join(stats) + "\n" + line + "\n")
    print("\t".join(f"{k}={v}" for k, v in stats.items()))


if __name__ == "__main__":
    main()
