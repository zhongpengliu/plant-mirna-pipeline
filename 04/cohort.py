"""按相同样本顺序建立一个独立的联合预测目录。可指定排除一个样本。"""
import argparse
import csv
from pathlib import Path


def select(names, omit):
    if not names or len(set(names)) != len(names):
        raise ValueError("样本表为空或编号重复")
    if omit and omit not in names:
        raise ValueError(f"排除样本未见于本批放行表。{omit}")
    chosen = [s for s in names if s != omit]
    if not chosen:
        raise ValueError("不能排除全部文库")
    return chosen


def cohort(omit):
    return f"without_{omit}" if omit else "all"


def samples():
    with Path("inputs/samples.tsv").open() as handle:
        return [r["sample"] for r in csv.DictReader(handle, delimiter="\t")]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("method", choices=["mirador", "srnaminer", "shortstack"])
    parser.add_argument("--omit", help="排除的一个样本编号，默认不排除")
    args = parser.parse_args()
    names = select(samples(), args.omit)
    out = Path.cwd() / args.method / cohort(args.omit)
    out.mkdir(parents=True)
    (out / "libraries.txt").write_text("\n".join(names) + "\n")
    print(out)
