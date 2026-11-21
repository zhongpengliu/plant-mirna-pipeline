#!/usr/bin/env python3
"""生成各建库结构的小型合成 FASTQ（确定性，可重复）。

插入片段模拟植物 small RNA：少量高丰度 miRNA（Zipf 分布、5′U 偏好、20–22 nt）
+ 多样的 24 nt siRNA（5′A 偏好），使普通建库两端碱基明显不均匀。

  python3 make_synthetic.py --type plain --reads 30000 --seed 1 -o plain.fq.gz
类型：plain | plain_trimmed | umi_in_header | qiaseq_umi | random_4n | cats
"""
import argparse
import gzip
import random

TRUSEQ = "TGGAATTCTCGGGTGCCAAGGAACTCCAGTCACATCACGATCTCGTATGCCGTCTTCTGCTTG"
QIASEQ = "AACTGTAGGCACCATCAAT"
QIASEQ_TAIL = "AGATCGGAAGAGCACACGTCTGAACTCCAGTCACATCACGATCTCGTATGCC"
CATS_ADAPTER = "GATCGGAAGAGCACACGTCTGAACTCCAGTCACATCACGATCTCGTATGCC"
TYPES = ("plain", "plain_trimmed", "umi_in_header", "qiaseq_umi", "random_4n", "cats")


def rand_seq(rng, n):
    return "".join(rng.choice("ACGT") for _ in range(n))


def build_pool(rng):
    mirnas = []
    for i in range(40):
        length = rng.choice((20, 21, 21, 21, 22))
        mirnas.append("T" + rand_seq(rng, length - 1))
    weights = [1.0 / (i + 1) ** 1.2 for i in range(len(mirnas))]
    return mirnas, weights


def insert(rng, mirnas, weights):
    if rng.random() < 0.3:  # 24 nt siRNA，5′A 偏好，序列多样
        return ("A" if rng.random() < 0.7 else rng.choice("CGT")) + rand_seq(rng, 23)
    return rng.choices(mirnas, weights)[0]


def make_reads(kind, n, seed, read_len=None):
    rng = random.Random(seed)
    mirnas, weights = build_pool(random.Random(12345))  # 各样本共享同一 miRNA 库
    read_len = read_len or (75 if kind == "qiaseq_umi" else 50)
    molecules = []
    for i in range(n):
        ins = insert(rng, mirnas, weights)
        header = f"SYN:{seed}:FC:1:1101:{i // 1000}:{i % 1000} 1:N:0:ATCACG"
        if kind == "plain":
            seq = ins + TRUSEQ
        elif kind == "plain_trimmed":
            seq = ins
        elif kind == "umi_in_header":
            header = f"SYN:{seed}:FC:1:1101:{i // 1000}:{i % 1000}_{rand_seq(rng, 12)} 1:N:0:ATCACG"
            seq = ins + TRUSEQ
        elif kind == "qiaseq_umi":
            # 约 20% 的 reads 是同一分子的 PCR 重复（相同插入 + 相同 UMI）
            if molecules and rng.random() < 0.2:
                ins, umi = rng.choice(molecules)
            else:
                umi = rand_seq(rng, 12)
                molecules.append((ins, umi))
            seq = ins + QIASEQ + umi + QIASEQ_TAIL
        elif kind == "random_4n":
            seq = rand_seq(rng, 4) + ins + rand_seq(rng, 4) + TRUSEQ
        elif kind == "cats":
            seq = rand_seq(rng, 3) + ins + "A" * 15 + CATS_ADAPTER
        else:
            raise ValueError(kind)
        seq = seq[:read_len] if kind != "plain_trimmed" else seq
        yield header, seq


def write(path, kind, n, seed, read_len=None):
    with gzip.open(path, "wt") as out:
        for header, seq in make_reads(kind, n, seed, read_len):
            out.write(f"@{header}\n{seq}\n+\n{'I' * len(seq)}\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--type", choices=TYPES, required=True)
    parser.add_argument("--reads", type=int, default=30000)
    parser.add_argument("--seed", type=int, default=1)
    parser.add_argument("--read-length", type=int)
    parser.add_argument("-o", "--output", required=True)
    args = parser.parse_args()
    write(args.output, args.type, args.reads, args.seed, args.read_length)


if __name__ == "__main__":
    main()
