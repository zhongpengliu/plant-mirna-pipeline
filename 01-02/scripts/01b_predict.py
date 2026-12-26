"""01b A 集。分样后仅用 A 预测，输出原始候选、公共内部锚点及待验证的起点。"""
import re
import sys
from collections import Counter
from batch import run_samples
from pathlib import Path

from fastq_io import read_samples, records, write_table
import findadapt
from project import MODE, ADAPTER
from sampling import QC, sample_reads, table

TOOLS = Path("tools").resolve()
sys.path.insert(0, str(TOOLS))
try:
    from dnapilib.apred import iterative_adapter_prediction
except ModuleNotFoundError as err:
    if err.name != "dnapilib":
        raise
    iterative_adapter_prediction = None

OUT = Path("01b_prediction")


def predict_adapter(folder, n):
    fastq = (folder / "A.fq.gz").resolve()
    # 保留 DNApi 的默认 k、ratio 和组装方法，显式传入实际 A 集大小。
    if iterative_adapter_prediction is None:
        return dict(A_reads=n, DNApi="-", dnapi_flag="NOT_INSTALLED")
    try:
        ranked = iterative_adapter_prediction(str(fastq), [1.2, 1.3, 1.4], [9, 11], n)
    except (ValueError, IndexError) as err:
        # 原版在所有 k-mer 被滤掉时会访问空列表或对空集合取最小长度。
        if str(err) not in ("min() arg is an empty sequence", "list index out of range"):
            raise
        ranked = []
    if ranked:
        write_table(folder / "dnapi.tsv", [dict(sequence=s, score=v) for s, v in ranked])
    seq = ranked[0][0] if ranked else "-"
    flag = "OK" if re.fullmatch("[ACGT]{9,}", seq) else "NO_RESULT"
    return dict(A_reads=n, DNApi=seq, dnapi_flag=flag)


def candidate_seeds(pred):
    """只合并相同种子，错开 1 nt 的候选在 B 分别检验。"""
    declared = pred["declared"]
    if declared != "AUTO" and not re.fullmatch("[ACGT]{12,}", declared):
        raise ValueError("INVALID_DECLARED_ADAPTER")
    seeds = {}
    for key, use in (("DNApi", pred["dnapi_flag"] == "OK"),
                     ("FindAdapt", pred["log_flag"] == "OK"), ("declared", declared != "AUTO")):
        if use:
            seeds.setdefault(pred[key][:12], []).append(key)
    return {seed: "|".join(sources) for seed, sources in seeds.items()}


def usable(anchor):
    return (len(anchor) == 12 and set(anchor) <= set(b"ACGT") and len(set(anchor)) >= 3
            and max(Counter(anchor).values()) <= 9)


def discover(fastq, seed):
    """取 A 中包含预测种子的上下文，锚点优先用第 6–17 位，避开 ±2 的争议位。"""
    motif = seed.encode()
    windows = {offset: Counter() for offset in (5, 4, 3)}
    before = [Counter(), Counter()]
    for _, seq, qual in records(fastq):
        i = seq.find(motif)
        if i < 0 or seq.find(motif, i+1) >= 0:
            continue
        for j in (0, 1):
            k = i-2+j
            if k >= 0 and qual[k] >= 53 and seq[k] in b"ACGT":
                before[j][chr(seq[k])] += 1
        for offset, freq in windows.items():
            part = seq[i+offset:i+offset+12]
            if len(part) == 12 and b"N" not in part:
                freq[part] += 1
    upstream = "".join(c.most_common(1)[0][0] if c else "N" for c in before)
    for offset, freq in windows.items():
        if freq:
            anchor, hits = freq.most_common(1)[0]
            if usable(anchor):
                return dict(anchor=anchor.decode(), offset=offset, A_seed_anchor=hits,
                            left=upstream + seed[:offset])
    return dict(anchor="-", offset=0, A_seed_anchor=0, left="-")


def predict(row):
    name = row["sample"]
    folder = OUT / name
    folder.mkdir()
    sampling = sample_reads(row, folder)
    print(name, "已按来源拆分 A/B/C，开始预测", flush=True)
    n = sum(r["A"] for r in sampling)
    declared = (row.get("adapter_3p") or ADAPTER).upper()
    pred = dict(sample=name, **predict_adapter(folder, n), **findadapt.predict(folder, n),
                declared=declared, requested_mode=row.get("library_mode") or MODE)
    candidates = []
    for seed, sources in candidate_seeds(pred).items():
        context = discover(folder / "A.fq.gz", seed)
        candidates.append(dict(sample=name, seed=seed, sources=sources, **context))
    if not candidates:
        candidates.append(dict(sample=name, seed="-", sources="-", anchor="-", offset=0, A_seed_anchor=0, left="-"))
    print(name, "A 集预测完成", flush=True)
    return sampling, pred, candidates


def main():
    rows = table(QC / "raw_qc_summary.tsv")
    manifest = read_samples()
    by_name = {r["sample"]: r for r in manifest}
    if any(r.get(k) != v for r in rows for k, v in by_name[r["sample"]].items()):
        raise ValueError("当前输入与 01a 样本表不一致")
    rows = [r for r in rows if (r.get("library_mode") or MODE) in ("auto","fixed_adapter","fixed_adapter_4N")]
    sampling, predictions, candidates = [], [], []
    for counts, pred, seeds in run_samples(predict, rows, OUT):
        sampling.extend(counts)
        predictions.append(pred)
        candidates.extend(seeds)
    write_table(OUT / "sampling.tsv", sampling)
    write_table(OUT / "predictions.tsv", predictions)
    write_table(OUT / "candidates.tsv", candidates)
    print("01b A 集完成，双工具预测见 predictions.tsv。B/C 尚未用于预测或裁决。")


if __name__ == "__main__":
    OUT.mkdir()
    main()
