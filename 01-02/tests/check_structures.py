"""验收合成文库。只读真值、放行表和最终 FASTQ，逐条核对身份、顺序、RNA 和质量。"""
import argparse
import csv
import gzip
from pathlib import Path


def table(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def records(path):
    reads = {}
    with gzip.open(path, "rt") as f:
        for header in f:
            seq, plus, qual = f.readline().rstrip(), f.readline(), f.readline().rstrip()
            if (not header.startswith("@") or header in reads or not plus.startswith("+")
                    or not seq or len(seq) != len(qual)):
                raise ValueError(f"损坏或重复的 FASTQ 记录 {path} {header}")
            reads[header] = (seq, qual)
    return reads


def check(fixture, run):
    cases, results = table(fixture/"scenarios.tsv"), table(run/"release.tsv")
    names = [r["sample"] for r in cases]
    if not names or len(set(names)) != len(names) or names != [r["sample"] for r in results]:
        raise ValueError("场景和放行表的样本或顺序不一致")
    expected_files = {r["sample"]+".clean.fq.gz" for r in results if r["status"] == "PASS"}
    if expected_files != {p.name for p in (run/"Cleandata").iterdir()}:
        raise ValueError("放行目录和样本清单不一致")
    for case, r in zip(cases, results, strict=True):
        key, expected = r["sample"], case["expected"]
        if case["reads"] != r["raw"] or r["status"] not in ("PASS","FAIL"):
            raise ValueError(f"{key} 原始条数或状态异常")
        ok = "LIMIT" if expected == "LIMIT" else ("MATCH" if expected == r["status"] else "DIFF")
        out = dict(**case, observed=r["status"], reason=r["reason"], mode=r["mode"], result=ok,
                   compared="NA", missing="NA", extra="NA", order="NA", RNA_diff="NA",
                   shorter="NA", longer="NA", quality_diff="NA", exact="NA")
        if r["status"] == "PASS":
            f = run/"Cleandata"/(key+".clean.fq.gz")
            if not f.is_symlink() or f != run/r["clean_fastq"]:
                raise ValueError(f"{key} 软链接与登记路径不一致")
            ref, got = records(fixture/"truth"/(key+".fq.gz")), records(f)
            if len(ref) != int(case["reads"]) or len(got) != int(r["clean"]):
                raise ValueError(f"{key} FASTQ 和登记数量不一致")
            shared = got.keys() & ref.keys()
            out.update(compared=len(shared), missing=len(ref)-len(shared), extra=len(got)-len(shared),
                       order="MATCH" if list(ref)==list(got) else "DIFF",
                       RNA_diff=sum(ref[k][0]!=got[k][0] for k in shared),
                       shorter=sum(len(ref[k][0])>len(got[k][0]) for k in shared),
                       longer=sum(len(ref[k][0])<len(got[k][0]) for k in shared),
                       quality_diff=sum(ref[k][1]!=got[k][1] for k in shared),
                       exact=sum(ref[k]==got[k] for k in shared))
        yield out


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    for name in ("fixture", "run", "output"):
        parser.add_argument(name,type=Path)
    parser.add_argument("--baseline",action="store_true", help="记录旧版本差异，不套用新版本期望去向")
    args = parser.parse_args()
    rows = list(check(args.fixture, args.run))
    with args.output.open("x") as f:
        writer = csv.DictWriter(f, list(rows[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    if not args.baseline and any(r["result"] == "DIFF" or (
            r["observed"]=="PASS" and (r["order"]!="MATCH" or r["exact"]!=int(r["reads"]))) for r in rows):
        raise SystemExit("存在去向或剪切真值差异，请查看输出表")
