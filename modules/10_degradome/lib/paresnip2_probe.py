#!/usr/bin/env python3
"""安装内部的真实引擎自检；样例读长不是正式分析的输入上限。"""
import csv
import hashlib
import json
import os
from pathlib import Path
import random
import re
import subprocess

PARAMETER_KEYS = ("use_transcriptome", "use_genome_gff", "include_UTR", "align_sRNAs", "use_conservation_filter",
    "use_mfe_filter", "mfe_filter_cutoff", "use_p_value", "p_value_cutoff", "filter_low_complexity_seqs",
    "category_0", "category_1", "category_2", "category_3", "category_4", "number_of_threads",
    "min_sRNA_abundance", "min_sRNA_length", "max_sRNA_length", "min_fragment_length", "max_fragment_length")


def digest(path):
    with Path(path).open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def probe(wrapper, rules, output, *, max_length=50, heap_gib=4):
    """由00在安装时运行；测试数据不加入正式输入，分析阶段不重复调用。"""
    if isinstance(max_length, bool) or not isinstance(max_length, int) or max_length < 50:
        raise ValueError("长度兼容性检查的最高长度必须为至少50的整数")
    if isinstance(heap_gib, bool) or not isinstance(heap_gib, int) or heap_gib < 1:
        raise ValueError("检查所用Java堆预算必须为正整数GiB")
    wrapper, rules, output = Path(wrapper).resolve(), Path(rules).resolve(), Path(output).resolve()
    if output.exists() and any(output.iterdir()):
        raise ValueError(f"兼容性检查目录非空，需独立安装临时目录：{output}")
    output.mkdir(parents=True, exist_ok=True)
    mature = "TGAAGCTGCCAGCATGATCTA"
    complement = mature.translate(str.maketrans("ACGT", "TGCA"))[::-1]
    generator = random.Random(20261024)
    reference = "".join(generator.choices("ACGT", k=60)) + complement + "".join(generator.choices("ACGT", k=max(100, max_length + 20)))
    # 完美配对时，降解5′端对应成熟序列第10位在转录本上的位置。
    cleavage = 61 + len(mature) - 10
    tag = reference[cleavage - 1:cleavage - 1 + max_length]
    # 必须改最后一位；例如51nt仅第51位不同，才能排除引擎只读前50位的假兼容。
    wrong = tag[:-1] + next(base for base in "ACGT" if base != tag[-1])
    # 背景标签有独立的真实匹配，避免把“整库没有任何匹配”的边界与错配判别混淆。
    background = [reference[29:29 + max_length]] * 2
    cases = ((f"whole_{max_length}nt", [tag] * 9 + background, 9),
             ("mismatch_at_last_nt", [wrong] * 9 + background, 0),
             (f"all_lengths_16_to_{max_length}", [tag[:length] for length in range(16, max_length + 1) for _ in range(2)] + background, 2 * (max_length - 15)),
             ("production_mfe_and_p_value", [tag] * 100 + background, 100))
    reports = []
    for case_index, (name, reads, expected) in enumerate(cases, 1):
        folder = output / name
        folder.mkdir()
        mrna, srna, pare = folder / "transcripts.fa", folder / "mature.fa", folder / "degradome.fa"
        mrna.write_text(f">probe_transcript\n{reference}\n")
        srna.write_text(f">probe_miRNA\n{mature}\n")
        pare.write_text("".join(f">r{i}\n{read}\n" for i, read in enumerate(reads, 1)))
        parameters = folder / "parameters.txt"
        filters = "true" if name == "production_mfe_and_p_value" else "false"
        values = ("true", "false", "true", "false", "false", filters, "0.7", filters, "0.05", "false",
                  "true", "true", "true", "true", "false", "1", "1", "19", "24",
                  str(min(map(len, reads))), str(max(map(len, reads))))
        parameters.write_text("".join(f"{key}={value}\n" for key, value in zip(PARAMETER_KEYS, values)))
        result = folder / "official"
        result.mkdir()
        command = [str(wrapper), "-parameters", str(parameters), "-targeting_rules", str(rules),
                   "-srna_files", str(srna), "-pare_files", str(pare), "-reference", str(mrna), "-output_dir", str(result)]
        environment = dict(os.environ, PARESNIP2_WORKDIR=str(folder / "runtime"),
                           JAVA_TOOL_OPTIONS=f"-Xmx{heap_gib}g -Djava.awt.headless=true")
        for variable in ("_JAVA_OPTIONS", "JDK_JAVA_OPTIONS"):
            environment.pop(variable, None)
        print(f"长度检查 {case_index}/{len(cases)}：{name}；真实引擎初始化需等待，日志：{folder / 'engine.log'}", flush=True)
        with (folder / "engine.log").open("w") as handle:
            # 官方引擎首次建立相似性表较慢；为低频CPU保留足够时间，不把正常初始化当作失败。
            subprocess.run(command, stdout=handle, stderr=subprocess.STDOUT, env=environment, check=True, timeout=600)
        messages = (folder / "engine.log").read_text(errors="replace")
        if re.search(r"Exception|OutOfMemoryError|NoClassDefFoundError|\bSEVERE\b", messages):
            raise ValueError(f"PAREsnip2真实兼容性检查发生内部错误：{folder / 'engine.log'}")
        csv_files = list(result.glob("*.csv"))
        if len(csv_files) != 1:
            raise ValueError(f"PAREsnip2未生成完整检查结果：{folder}")
        with csv_files[0].open(newline="") as handle:
            reader = csv.DictReader(handle, strict=True)
            required = {"Short Read ID", "Gene ID", "Cleavage Position", "Fragment Abundance", "Alignment Score"}
            if not required <= set(reader.fieldnames or ()):
                raise ValueError(f"PAREsnip2检查CSV格式异常：{csv_files[0]}")
            records = list(reader)
        matching = [r for r in records if int(r["Cleavage Position"]) == cleavage and float(r["Alignment Score"]) == 0]
        abundances = {float(r["Fragment Abundance"]) for r in matching}
        if (expected and abundances != {expected}) or (not expected and matching):
            raise ValueError(f"固定版本未通过全长降解匹配检查{name}：预期位点{cleavage}丰度{expected}，实际{sorted(abundances)}。"
                             f"不会自动裁短输入；保留证据于{folder}")
        reports.append(dict(case=name, expected_abundance=expected, observed_abundances=sorted(abundances),
                            cleavage_position=cleavage, csv_sha256=digest(csv_files[0]), command=command))
        print(f"长度检查通过：{name}；目标切割点丰度{sorted(abundances)}", flush=True)
    report = dict(max_verified_fragment_length=max_length, min_verified_fragment_length=16,
                  verification="real fixed PAREsnip2 engine: full positive, late mismatch negative, mixed lengths abundance",
                  rules_sha256=digest(rules), cases=reports,
                  production_filters_verified=True, mapping_probes_use_mfe_and_p_value=False)
    (output / "probe.json").write_text(json.dumps(report, indent=2) + "\n")
    return report
