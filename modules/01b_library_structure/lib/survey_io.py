#!/usr/bin/env python3
"""抽样、哈希与只读输入契约。不修改原始 FASTQ。"""
from __future__ import annotations
import gzip, hashlib, json, re
from pathlib import Path

class SurveyError(Exception):
    pass

def sha256_file(path, buf=1 << 20):
    h = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(buf), b""):
            h.update(block)
    return h.hexdigest()

def sha256_text(text: str) -> str:
    return hashlib.sha256(text.encode("utf-8")).hexdigest()

def open_text(path):
    path = Path(path)
    with path.open("rb") as probe:
        magic = probe.read(2)
    return gzip.open(path, "rt") if magic == b"\x1f\x8b" else path.open("rt")

def iter_fastq(path):
    with open_text(path) as handle:
        index = 0
        while True:
            header = handle.readline()
            if not header:
                return
            sequence = handle.readline()
            plus = handle.readline()
            quality = handle.readline()
            if not header.startswith("@") or not plus.startswith("+") or not quality:
                raise SurveyError(f"{path} 第 {index * 4 + 1} 行附近不是合法 FASTQ 记录")
            seq, qual = sequence.rstrip("\n"), quality.rstrip("\n")
            if not seq or len(seq) != len(qual):
                raise SurveyError(f"{path} 第 {index + 1} 条 read 的序列与质量长度不一致")
            yield header[1:].rstrip("\n"), seq.upper()
            index += 1

def verify_pinned_file(spec):
    path = Path(spec["path"])
    if not path.is_file() or path.stat().st_size == 0:
        raise SurveyError(f"契约文件不存在或为空：{path}")
    digest = sha256_file(path)
    if digest != spec["sha256"]:
        raise SurveyError(f"契约哈希不一致：{path} 实际 {digest} 期望 {spec['sha256']}")
    return digest

def stratum_windows(total, n_per, names=("head", "middle", "tail")):
    if total < 1:
        raise SurveyError("文库 reads 总数必须为正整数")
    if n_per < 1:
        raise SurveyError("每层抽样数必须为正整数")
    n = min(n_per, total)
    starts = {
        "head": 0,
        "middle": max(0, (total // 2) - (n // 2)),
        "tail": max(0, total - n),
    }
    windows = []
    for name in names:
        start = starts[name]
        windows.append((name, start, start + n))
    # 短库可能窗口重叠，保留层名但在结果中标记 overlap。
    return windows

def stratified_sample(path, total, n_per, names=("head", "middle", "tail")):
    """单次顺序扫描，按已知总数在头/中/尾各取连续窗口。"""
    windows = stratum_windows(total, n_per, names)
    wanted = {name: [] for name, _, _ in windows}
    # 按起始位置扫描；重叠窗口同时写入。
    max_end = max(end for _, _, end in windows)
    for index, (header, seq) in enumerate(iter_fastq(path)):
        if index >= max_end:
            break
        for name, start, end in windows:
            if start <= index < end:
                wanted[name].append((header, seq))
    observed = index + 1 if max_end else 0
    if total and observed < min(total, max_end):
        raise SurveyError(f"{path} 可读记录 {observed}，少于配置窗口终点 {max_end}（配置 total={total}）")
    return wanted, windows
