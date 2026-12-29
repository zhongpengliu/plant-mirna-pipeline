"""按样本 ID 核对 02c 交付。03c、03d 和 04 共用，不依赖清洗环境。"""
import csv
from pathlib import Path
import re


def sample_rows(path, required):
    """两份样本表均要求身份唯一。重复列名会被 DictReader 静默覆盖。"""
    with path.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        fields = reader.fieldnames or []
        columns = {"sample", "group", "replicate", *required}
        if len(fields) != len(set(fields)) or not columns.issubset(fields):
            raise ValueError(f"{path} 缺少必要字段或列名重复")
        rows = list(reader)
    if not rows:
        raise ValueError(f"{path} 样本表为空")
    names, replicates = set(), set()
    for row in rows:
        if None in row or any(row[k] is None for k in columns):
            raise ValueError(f"{path} 列数异常 {row}")
        name, group, rep = row["sample"], row["group"], row["replicate"]
        if (not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", name)
                or not group.strip() or not rep.strip() or group != group.strip() or rep != rep.strip()):
            raise ValueError(f"{path} 样本名、组或重复号有误 {row}")
        if name in names or (group, rep) in replicates:
            raise ValueError(f"{path} 样本或组内重复号重复 {name}")
        names.add(name)
        replicates.add((group, rep))
    return rows


def released(folder):
    original = sample_rows(folder / "samples.tsv", {"fastq"})
    rows = sample_rows(folder / "release.tsv", {"status", "clean", "clean_fastq"})
    identity = ("sample", "group", "replicate")
    if {tuple(r[k] for k in identity) for r in rows} != {tuple(r[k] for k in identity) for r in original}:
        raise ValueError("samples.tsv 和 release.tsv 的样本、组或重复号不一致")
    passed, files = [], set()
    for row in rows:
        name = row["sample"]
        if row["status"] == "FAIL" and row["clean_fastq"] in {"-", ""}:
            continue
        if row["status"] != "PASS" or not row["clean"].isdigit() or int(row["clean"]) < 1:
            raise ValueError(f"release.tsv 放行状态、文件或计数异常 {name}")
        # 02c 按样本名发布链接。独立导出的同名实体文件也可用。
        path = folder / row["clean_fastq"]
        expected = Path("Cleandata") / f"{name}.clean.fq.gz"
        if Path(row["clean_fastq"]) != expected or not path.is_file() or not path.stat().st_size:
            raise ValueError(f"放行 FASTQ 缺失、为空或与样本不符 {name}")
        if path.is_symlink() and not path.samefile(folder / "02a_clean/cleandata" / expected.name):
            raise ValueError(f"放行 FASTQ 链接与样本不符 {name}")
        info = path.stat()
        key = info.st_dev, info.st_ino
        if key in files:
            raise ValueError(f"多份样本使用同一个 Clean FASTQ {name}")
        files.add(key)
        passed.append(row)
    if not passed:
        raise ValueError("release.tsv 无放行样本")
    return passed
