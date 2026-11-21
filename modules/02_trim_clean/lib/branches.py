#!/usr/bin/env python3
"""02 按 01b 的 library_structure.json 选择处理分支（v2.2.0）。

分支（每个样本最终都产出 results/<sample>_trimmed.fq.gz 及其 FastQC）：
  plain          原主线：Trim Galore（--small_rna 或 --adapter），参数与 v2.1.12 相同
  umi_in_header  Trim Galore 去接头 → 按 read ID 中已有 UMI 去重（不再提取）
  qiaseq_umi     umi_tools extract（regex：接头 + 12 nt UMI）→ cutadapt 质量/长度 → UMI 去重
  random_4n      cutadapt 去接头（长度下限 +2n）→ cutadapt 两端各切 n nt + 长度过滤
  cats           cutadapt 左端切 3 nt + 去 polyA 后的接头 + --poly-a 去 polyA（cutadapt ≥4.4）+ 长度过滤

本文件只生成命令计划；执行与并行由 run_samples.py 负责。也提供 02_check 的残留探针：
  python3 branches.py probe      # 输出 sample<TAB>probe
"""
import argparse
from dataclasses import dataclass, field
from pathlib import Path
import shlex
import sys

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "scripts"))
import pipeline_config  # noqa: E402
from library_structure import (load, residual_probe as json_probe, sample_adapter, sample_entry,  # noqa: E402
                               trim_adapter, trim_mode, valid_adapter)
from project import load_samples, settings, tool_cmd as tool  # noqa: E402

QUALITY = "20"             # 与 v2.1.12 相同（Trim Galore 默认也是 20）
STRINGENCY = "3"           # Trim Galore --stringency 3 ≙ cutadapt -O 3
ERROR_RATE = "0.1"         # Trim Galore / cutadapt 默认
ILLUMINA_SMALL_RNA = "TGGAATTCTCGGGTGCCAAGG"
SMALL_RNA_PROBE = ILLUMINA_SMALL_RNA[:12]
EXTRACTED_UMI_PATTERN = r"^\S*_([ACGTN]+)(?=\s|$)"   # umi_tools extract 追加在 read ID 末尾的 _UMI


@dataclass
class Plan:
    sample: str
    branch: str
    final: Path
    workdir: Path
    steps: list = field(default_factory=list)   # [(名称, argv 列表)]
    notes: list = field(default_factory=list)

    def describe(self):
        return "\n".join(f"# {name}: {shlex.join(argv)}" for name, argv in self.steps)


def resolve_adapter(kind, mode, row, lib):
    """返回 (adapter 序列或 None=用 --small_rna, 来源说明)。不做任何静默回退。"""
    entry = sample_entry(lib, row["sample"])
    if mode == "explicit":
        seq = (row.get("adapter_3p") or "").strip()
        if not valid_adapter(seq):
            raise ValueError(f"样本 {row['sample']} adapter_3p={seq!r} 无效；explicit 模式只用样本表接头，不回退")
        return seq, "samples.tsv adapter_3p（MIRNA_TRIM_MODE=explicit）"
    if kind == "cats":
        return trim_adapter(lib, row["sample"]), "CATS 结构（polyA 之后的接头）"
    if mode == "library_structure" or kind == "qiaseq_umi":
        seq = sample_adapter(lib, row["sample"])
        if not valid_adapter(seq):
            raise ValueError(f"样本 {row['sample']} 在 library_structure.json 中没有可用接头（{seq!r}）；"
                             "请在 config.yaml library_structure_params.adapter_3p 指定或改用 explicit")
        return seq, "library_structure.json"
    # small_rna
    probe = entry.get("adapter_probe")
    if probe and probe != SMALL_RNA_PROBE and not entry.get("adapter_trimmed"):
        raise ValueError(f"样本 {row['sample']}：01b 检测到的接头前缀是 {probe}，不是 Illumina small RNA "
                         f"({SMALL_RNA_PROBE})；MIRNA_TRIM_MODE=small_rna 会用错接头。"
                         "请改为 MIRNA_TRIM_MODE=library_structure 或 explicit")
    if kind == "random_4n":
        return ILLUMINA_SMALL_RNA, "Illumina small RNA 接头（MIRNA_TRIM_MODE=small_rna）"
    return None, "--small_rna（MIRNA_TRIM_MODE=small_rna）"


def trim_galore(adapter, config, cores, outdir, source, fastqc):
    args = ["trim_galore", *(["--small_rna"] if adapter is None else ["--adapter", adapter]),
            "--length", config["MIRNA_MIN_LENGTH"], "--max_length", config["MIRNA_MAX_LENGTH"],
            "--quality", QUALITY, "--stringency", STRINGENCY, "--phred33", "--cores", cores]
    if fastqc:
        args.append("--fastqc")
    return tool("mirna-qc", *args, "--output_dir", outdir, source)


def fastqc(path, outdir):
    return tool("mirna-qc", "fastqc", "--threads", "1", "--outdir", outdir, path)


def umi_steps(plan, trimmed, patterns, dedup_mode):
    """UMI 分支的收尾：按 read ID 中的 UMI 精确去重（或 umi.dedup=none 时原样保留）。"""
    if dedup_mode == "none":
        plan.steps.append(("copy", ["cp", str(trimmed), str(plan.final)]))
        plan.notes.append("umi.dedup=none：保留 PCR 重复")
        return
    argv = tool("mirna-core", "python3", ROOT / "modules/02_trim_clean/lib/umi_dedup_fastq.py",
                "--input", trimmed, "--output", plan.final, "--stats", plan.workdir / "umi_dedup.tsv")
    for p in patterns:
        argv += ["--pattern", p]
    plan.steps.append(("umi_dedup", argv))


def build_plan(row, lib, config, module, cores, source, umi=None):
    """为一个样本生成命令计划。module = modules/02_trim_clean；source = 原始 FASTQ 链接；
    umi = pipeline_config.umi_settings() 的结果（缺省用默认值）。"""
    kind = lib["library_structure"]
    mode = trim_mode(config)
    umi = umi or pipeline_config.umi_settings({})
    structure = lib["structure"]
    results = module / "results"
    sample = row["sample"]
    work = results / "_work" / sample
    plan = Plan(sample, kind, results / f"{sample}_trimmed.fq.gz", work)
    final = plan.final
    min_len, max_len = int(config["MIRNA_MIN_LENGTH"]), int(config["MIRNA_MAX_LENGTH"])
    adapter, source_note = resolve_adapter(kind, mode, row, lib)
    plan.notes.append(f"adapter={adapter or '--small_rna'}（{source_note}）")

    def cutadapt(*args):
        return tool("mirna-qc", "cutadapt", "-j", cores, *args)

    if kind == "plain":   # v2.1.12 主线，命令逐字不变（Trim Galore 自带 --fastqc）
        plan.steps.append(("trim_galore", trim_galore(adapter, config, cores, results, source, fastqc=True)))
        return plan
    if kind == "umi_in_header":
        trimmed = work / f"{sample}_trimmed.fq.gz"   # Trim Galore 按输入链接名命名
        plan.steps.append(("trim_galore", trim_galore(adapter, config, cores, work, source, fastqc=False)))
        umi_steps(plan, trimmed, structure["umi"].get("header_patterns") or (), umi["dedup"])
    elif kind == "qiaseq_umi":
        k, mm = int(structure["umi"]["length"]), umi["qiaseq_adapter_mismatches"]
        pattern = f".+(?P<discard_1>{adapter.upper().replace('N', '.')}){{s<={mm}}}(?P<umi_1>.{{{k}}})(?P<discard_2>.*)"
        extracted, trimmed = work / "umi_extracted.fq.gz", work / "quality_length.fq.gz"
        plan.steps.append(("umi_tools_extract", tool(
            "mirna-qc", "umi_tools", "extract", "--extract-method=regex", f"--bc-pattern={pattern}",
            "-I", source, "-S", extracted, "--filtered-out", work / "no_adapter_umi.fq.gz",
            "-L", work / "umi_tools_extract.log")))
        plan.steps.append(("cutadapt_quality_length", cutadapt(
            "-q", QUALITY, "-m", min_len, "-M", max_len, "-o", trimmed, extracted)))
        umi_steps(plan, trimmed, [EXTRACTED_UMI_PATTERN], umi["dedup"])
    elif kind == "random_4n":
        n5, n3 = int(structure.get("trim_5p", 4)), int(structure.get("trim_3p_after_adapter", 4))
        first = work / "adapter_trimmed.fq.gz"
        skip_adapter = structure.get("adapter_trimmed") and mode != "explicit"
        if skip_adapter:
            plan.notes.append("01b 判定数据已去过接头：只做质量修剪和两端切除")
        adapter_args = [] if skip_adapter else ["-a", adapter, "-O", STRINGENCY, "-e", ERROR_RATE]
        plan.steps.append(("cutadapt_adapter", cutadapt(
            *adapter_args, "-q", QUALITY, "-m", min_len + n5 + n3, "-o", first, source)))
        plan.steps.append(("cutadapt_trim_4n", cutadapt(
            "-u", n5, "-u", -n3, "-m", min_len, "-M", max_len, "-o", final, first)))
    elif kind == "cats":
        plan.steps.append(("cutadapt_cats", cutadapt(
            "-u", int(structure.get("trim_5p", 3)), "-a", adapter, "--poly-a", "-O", STRINGENCY, "-e", ERROR_RATE,
            "-q", QUALITY, "-m", min_len, "-M", max_len, "-o", final, source)))
        plan.notes.append("CATS：polyA 修剪会同时去掉 miRNA 3′ 端本身的 A（该建库固有限制）")
    else:
        raise ValueError(f"02 不支持的建库类型：{kind}；请为新类型在 branches.py 增加分支")
    plan.steps.append(("fastqc", fastqc(final, results)))
    return plan


def residual_probe(row, lib, mode):
    """02_check 的接头残留探针：explicit 用样本表接头；plain/umi_in_header/random_4n + small_rna 用 Illumina 探针。"""
    kind = lib["library_structure"]
    if mode == "explicit":
        return (row.get("adapter_3p") or "")[:12]
    if mode == "small_rna" and kind in ("plain", "umi_in_header", "random_4n"):
        return SMALL_RNA_PROBE
    return json_probe(lib, row["sample"])


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("command", choices=("probe",))
    parser.parse_args()
    try:
        config = settings(ROOT)
        rows = load_samples(ROOT)
        lib = load(ROOT, rows)
        mode = trim_mode(config)
        for row in rows:
            print(f"{row['sample']}\t{residual_probe(row, lib, mode)}")
    except (OSError, ValueError, KeyError) as error:
        sys.exit(f"02 分支配置错误：{error}")


if __name__ == "__main__":
    main()
