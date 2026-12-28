"""只生成合成 FASTQ、样本表和独立真值。运行时仅交给 01a 原始 FASTQ 与样本表。"""
import gzip
import random
import sys
from pathlib import Path

REF = Path(__file__).resolve().parents[1] / "references"
PANEL = [s for s in (REF/"plant_mature.fa").read_text().splitlines()[1::2] if 20 <= len(s) <= 23]
AD = (REF/"known_adapters.fa").read_text().splitlines()[3]
# 场景、声明、期望去向、结构证据来源。LIMIT 为仅凭固定区前序列不能识别用途的压力测试。
CASES = [
    ("plain", "auto", "PASS", ""),
    ("tail36", "auto", "PASS", ""),
    ("tail80", "auto", "FAIL", ""),
    ("four", "fixed_adapter_4N", "PASS", ""),
    ("four", "auto", "FAIL", ""),
    ("mixed25", "auto", "FAIL", ""),
    ("mixed06", "auto", "FAIL", ""),
    ("right4", "auto", "FAIL", ""),
    ("umi12", "umi", "FAIL", ""),
    ("umi12", "auto", "FAIL", ""),
    ("post_umi", "umi", "FAIL", ""),
    ("post_umi", "auto", "LIMIT", ""),
    ("sparse", "auto", "FAIL", ""),
    ("sparse", "fixed_adapter", "PASS", "kit_manual"),
    ("dominant", "auto", "FAIL", ""),
    ("removed", "adapter_removed", "PASS", ""),
    ("plain", "fixed_adapter_4N", "FAIL", ""),
    ("four", "fixed_adapter", "FAIL", "provider"),
]


def generate(folder, key, case, seed, count):
    rng = random.Random(seed)
    def dna(length):
        return "".join(rng.choices("ACGT", k=length))

    with gzip.open(folder/"rawdata"/key, "wt") as raw, gzip.open(folder/"truth"/key, "wt") as truth:
        for j in range(count):
            ref = case != "sparse" and j % 3 == 0
            rna = rng.choice(PANEL) if ref else dna(rng.randint(18, 30))
            if case.startswith("tail") and len(rna) < 30 and rng.randrange(100) < int(case[4:]):
                rna += "T"  # 真 RNA 的非模板末端，不能随接头剪掉
            if case == "dominant" and ref:
                # 最高丰度参考支撑 0/0，去掉它后 0/1 占多数。
                x = rng.random()
                rna = PANEL[0] if x < .62 else (PANEL[1]+"T" if x < .88 else rng.choice(PANEL[2:9]))
            left = right = ""
            if case == "four" or (case.startswith("mixed") and rng.randrange(100) < int(case[5:])):
                left, right = dna(4), dna(4)
            if case == "right4":
                right = dna(4)
            if case == "umi12":
                left = dna(12)
            after = dna(12) if case == "post_umi" else ""
            seq = rna if case == "removed" else (left+rna+right+AD+after+dna(57))[:60]
            qual = list("I"*len(seq))
            qual[j % len(seq)] = "9"  # 单个 Q24，保留整条 RNA，便于核对质量位置
            q = "".join(qual)
            title = f"@SIM:1:F:2:1101:{seed}:{j}"
            raw.write(f"{title}\n{seq}\n+\n{q}\n")
            truth.write(f"{title}\n{rna}\n+\n{q[len(left):len(left)+len(rna)]}\n")


def main(folder):
    folder.mkdir()
    (folder/"rawdata").mkdir()
    (folder/"truth").mkdir()
    # 相同场景的不同声明使用完全一致的解压内容，样本编号与顺序不编码结论。
    designs = {case: i for i, case in enumerate(sorted({c[0] for c in CASES}))}
    tags = random.Random(351).sample(range(100, 999), len(CASES))
    with (folder/"samples.tsv").open("x") as samples, (folder/"scenarios.tsv").open("x") as cases:
        print("sample","group","replicate","fastq","library_mode","adapter_3p","structure_source",
              sep="\t", file=samples)
        print("sample","scenario","reads","expected","seed","library_mode","structure_source",sep="\t",file=cases)
        for i, ((case, mode, expected, evidence), tag) in enumerate(zip(CASES, tags, strict=True)):
            key = f"T{tag}"
            seed, count = 65780 + designs[case], 16103 + 147*designs[case]
            given = AD if mode.startswith("fixed_adapter") else "auto"
            print(key, "group"+str(i%4), i+1, key+".fq.gz", mode, given, evidence, sep="\t", file=samples)
            print(key, case, count, expected, seed, mode, evidence or "-", sep="\t",file=cases)
            generate(folder, key+".fq.gz", case, seed, count)


if __name__ == "__main__":
    main(Path(sys.argv[1]))
