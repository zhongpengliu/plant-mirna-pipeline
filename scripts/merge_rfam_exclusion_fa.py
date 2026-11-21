#!/usr/bin/env python3
"""合并 Rfam 入选家族 FASTA 为去重排除库，保留家族头 RF#####;name。

用法：
  python3 scripts/merge_rfam_exclusion_fa.py \\
    --selected path/rfam15_1_selected_families.tsv \\
    --family-txt path/rfam15_1_family.txt.gz \\
    --cache-dir path/.rfam15_1_cache \\
    --output path/ncRNA_rfam15_1.fa.gz

规则：每条序列 U→T、非 ACGTN→N；完全相同序列只保留一条，多个家族以逗号连接：
  >RF00001;5S_rRNA,RF00005;tRNA

实现：写出 family\\tseq 临时行 → LC_ALL=C sort -k2,2 → 聚合，避免把全部唯一序列装进 Python 字典。
"""
import argparse
import gzip
import os
import subprocess
import sys
import tempfile
from pathlib import Path


def opener(path):
    # Rfam family.txt.gz 主体是 UTF-8，偶有 Latin-1/CP1252 脏字节；replace 不影响 RF id / 短名
    kw = {"encoding": "utf-8", "errors": "replace"}
    return gzip.open(path, "rt", **kw) if str(path).endswith(".gz") else open(path, **kw)


def load_names(family_txt):
    names = {}
    with opener(family_txt) as handle:
        for line in handle:
            cols = line.rstrip("\n").split("\t")
            if len(cols) >= 2 and cols[0].startswith("RF"):
                names[cols[0]] = cols[1]
    return names


def iter_seqs(fa_gz):
    seq = []
    with gzip.open(fa_gz, "rt", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if line.startswith(">"):
                if seq:
                    yield "".join(seq)
                seq = []
            else:
                seq.append(line.strip())
        if seq:
            yield "".join(seq)


def normalize(seq):
    s = seq.upper().replace("U", "T")
    return "".join(ch if ch in "ACGTN" else "N" for ch in s if not ch.isspace())


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--selected", type=Path, required=True)
    p.add_argument("--family-txt", type=Path, required=True)
    p.add_argument("--cache-dir", type=Path, required=True)
    p.add_argument("--output", type=Path, required=True)
    a = p.parse_args()
    names = load_names(a.family_txt)
    a.output.parent.mkdir(parents=True, exist_ok=True)
    tmpdir = tempfile.mkdtemp(prefix="rfam_merge_", dir=str(a.output.parent))
    raw_path = Path(tmpdir) / "family_seq.tsv"
    n_in = 0
    with raw_path.open("w") as raw:
        with a.selected.open() as handle:
            for line in handle:
                fam = line.split("\t", 1)[0].strip()
                if not fam:
                    continue
                path = a.cache_dir / f"{fam}.fa.gz"
                if not path.is_file():
                    sys.exit(f"缺少家族 FASTA：{path}")
                label = f"{fam};{names[fam]}" if fam in names else fam
                for seq_raw in iter_seqs(path):
                    seq = normalize(seq_raw)
                    if not seq:
                        continue
                    n_in += 1
                    # 序列中不应含制表符；标签亦然
                    raw.write(f"{label}\t{seq}\n")
    sorted_path = Path(tmpdir) / "family_seq.sorted.tsv"
    env = os.environ.copy()
    env["LC_ALL"] = "C"
    subprocess.check_call(
        ["sort", "-t", "\t", "-k2,2", "-o", str(sorted_path), str(raw_path)],
        env=env,
    )
    raw_path.unlink()
    tmp_out = a.output.with_suffix(a.output.suffix + ".tmp")
    n_unique = 0
    with sorted_path.open() as inp, gzip.open(tmp_out, "wt") as out:
        cur_seq = None
        labels = []
        for line in inp:
            label, seq = line.rstrip("\n").split("\t", 1)
            if cur_seq is None:
                cur_seq, labels = seq, [label]
            elif seq == cur_seq:
                if label not in labels:
                    labels.append(label)
            else:
                out.write(f">{','.join(labels)}\n{cur_seq}\n")
                n_unique += 1
                cur_seq, labels = seq, [label]
        if cur_seq is not None:
            out.write(f">{','.join(labels)}\n{cur_seq}\n")
            n_unique += 1
    sorted_path.unlink()
    os.rmdir(tmpdir)
    tmp_out.replace(a.output)
    print(
        f"merge_rfam_exclusion_fa: input_seqs={n_in} unique={n_unique} → {a.output}",
        file=sys.stderr,
    )


if __name__ == "__main__":
    main()
