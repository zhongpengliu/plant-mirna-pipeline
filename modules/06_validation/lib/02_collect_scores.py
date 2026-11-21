#!/usr/bin/env python3
"""02：四软件评分对应回来源，按原前体重叠与完全一致双臂分组；不改变 Pass/Fail。"""

import argparse
from collections import Counter, defaultdict
from pathlib import Path

from _common import (GROUP_FIELDS, HERE, MAP_FIELDS, TOOL_CODES, arm, check_hashes, digest, dna, default_results,
                     fasta, genome_position, indexed, number, offset, prefix, require,
                     table, tool_set, write_table)

SCORE_FIELDS = ("name", "mSeq", "mStart", "mStop", "msSeq", "msStart", "msStop",
                "precSeq", "precLen", "result", "flags", "numLibraries", "precision")
EXTRA_FIELDS = ("group_number", *GROUP_FIELDS[2:], "duplex_verified", "duplex_note",
                "mature_start", "mature_end", "mature_seq", "other_start", "other_end",
                "other_seq", "qualified_library_count", "qualified_libraries", "mature_input_arm")
LIBRARY_FIELDS = ("mirscore_id", "sample", "library", "input_arm1_reads", "input_arm2_reads",
                  "all_reads", "precision", "result", "flags")
GROUP_SUMMARY = ("group_number", *GROUP_FIELDS, "predicted_by", "passed_by", "name_prefix",
                 "submitted_count", "pass_count", "fail_count", "not_scored_count", "candidate_ids")


def check_inputs(results):
    """固定读取 01 实际使用的副本，不在评分后改读新版 05 文件。"""
    inputs = results / "inputs"
    check_hashes(inputs, "SHA256SUMS", ("hairpin.fa", "mature.fa", "id_map.tsv", "sample_libraries.tsv"))
    rows = table(inputs / "id_map.tsv", MAP_FIELDS)
    require(rows, "评分输入表为空")
    metadata = indexed(rows, "mirscore_id")
    hairpins, mature = fasta(inputs / "hairpin.fa"), fasta(inputs / "mature.fa")
    require(set(hairpins) == set(metadata), "前体 FASTA 与来源表编号不一致")
    require(set(mature) == set(metadata) | {name + ".star" for name in metadata}, "双臂 FASTA 编号不一致")
    for name, row in metadata.items():
        require(Path(name).name == name and name not in (".", ".."), "候选编号不能含目录")
        require(set(row["tools"].split(",")) <= set(TOOL_CODES), f"未知软件来源：{name}")
        require(row["strand"] in ("+", "-"), f"链无效：{name}")
        source, submitted = dna(row["source_seq"]), dna(row["submitted_seq"])
        start, end = number(row["source_start"], True), number(row["source_end"], True)
        left, right = number(row["submitted_start"], True), number(row["submitted_end"], True)
        require(0 < left <= start <= end <= right and len(source) == end - start + 1
                and len(submitted) == right - left + 1 and set(submitted) <= set("ACGT"), f"前体区间无效：{name}")
        begin = offset(start, end, left, right, row["strand"])
        require(submitted[begin:begin + len(source)] == source == dna(row["source_seq"])
                and hairpins[name] == submitted, f"来源前体与评分前体不一致：{name}")
        row.update(source_seq=source, submitted_seq=submitted)
        arms = [arm(row, f"arm{n}") for n in (1, 2)]
        for n, (a, b, sequence) in enumerate(arms, 1):
            position = offset(a, b, start, end, row["strand"])
            require(start <= a <= b <= end and source[position:position + len(sequence)] == sequence
                    and mature[name + (".star" if n == 2 else "")] == sequence, f"来源臂与 FASTA 不一致：{name}")
        require(arms[0][1] < arms[1][0] or arms[1][1] < arms[0][0], f"两条臂重叠：{name}")
        # 5p/3p 是前体转录方向上的先后，不是成熟臂/另一臂的丰度身份。
        arms.sort(reverse=row["strand"] == "-")
        for label, values in zip(("arm5p", "arm3p"), arms):
            row.update({f"{label}_{part}": value for part, value in zip(("start", "end", "seq"), values)})
    return metadata


def scored_duplex(row, score):
    """校验评分双臂，允许官方按 reads 丰度互换 mature/star，不能悄悄移动坐标。"""
    require(dna(score["precSeq"]) == dna(row["submitted_seq"]), f"评分前体不是本次提交序列：{row['mirscore_id']}")
    require(number(score["precLen"], True) == len(row["submitted_seq"]), "评分前体长度不一致")
    arms = []
    try:
        for label in ("m", "ms"):
            a, b = number(score[label + "Start"], True), number(score[label + "Stop"], True)
            seq = dna(score[label + "Seq"])
            if not (1 <= a <= b <= len(row["submitted_seq"]) and row["submitted_seq"][a - 1:b] == seq):
                return None
            arms.append((*genome_position(a, b, row), seq))
    except ValueError:
        return None
    expected = [arm(row, "arm1"), arm(row, "arm2")]
    if sorted(arms) != sorted(expected):
        return None
    return arms


def collect(results):
    names = ("02_candidate_scores.tsv", "02_library_scores.tsv", "02_groups.tsv")
    require(not any((results / name).exists() for name in names), "已有 02 输出，不覆盖")
    require("Run Completed!" in (results / "logs/01_run.log").read_text(), "评分日志没有完整结束标记")
    metadata = check_inputs(results)
    sample_rows = table(results / "inputs/sample_libraries.tsv", ("sample", "library"))
    sample_libraries = indexed(sample_rows, "library")
    samples = {r["sample"] for r in sample_rows}
    require(samples and len(samples) == len(sample_rows), "样本文库名称为空或重复")
    scores = indexed(table(results / "mirscore/miRScore_results.csv", SCORE_FIELDS, ","), "name")
    require(set(scores) <= set(metadata), "评分结果含未知候选，可能混用了旧输入")
    raw_reads = table(results / "mirscore/reads.csv", ("miRNA", "library", "mReads", "msReads", "allReads", "precision", "result", "flags"), ",")
    libraries, seen = defaultdict(list), set()
    for read in raw_reads:
        name, library = read["miRNA"], read["library"]
        require(name in scores and library in sample_libraries, f"未知候选或文库：{name}；{library}")
        sample = sample_libraries[library]["sample"]
        require((name, sample) not in seen and read["result"] in ("Pass", "Fail"), "文库记录重复或状态无效")
        seen.add((name, sample))
        counts = [number(read[field], True) for field in ("mReads", "msReads", "allReads")]
        require(min(counts) >= 0 and 0 <= number(read["precision"]) <= 100, "文库数值无效")
        libraries[name].append(dict(mirscore_id=name, sample=sample, library=library,
                                    input_arm1_reads=counts[0], input_arm2_reads=counts[1],
                                    all_reads=counts[2], precision=read["precision"], result=read["result"], flags=read["flags"]))

    groups = defaultdict(list)
    for name, row in metadata.items():
        row.update({field: "" for field in SCORE_FIELDS if field != "name"})
        row.update(result="NOT_SCORED", flags="miRScore 总结果未包含本提交记录", duplex_verified="NO",
                   duplex_note="未获得完整评分双臂", qualified_library_count="", qualified_libraries="")
        score = scores.get(name)
        if score is not None:
            require(score["result"] in ("Pass", "Fail"), f"评分状态无效：{name}")
            row.update({field: value for field, value in score.items() if field != "name"})
            arms = scored_duplex(row, score)
            if arms:
                for label, values in zip(("mature", "other"), arms):
                    row.update({f"{label}_{part}": value for part, value in zip(("start", "end", "seq"), values)})
                row.update(duplex_verified="YES", duplex_note="评分双臂与来源双臂一致（允许身份互换）",
                           mature_input_arm="arm1" if arms[0] == arm(row, "arm1") else "arm2")
            if libraries[name]:
                require({read["sample"] for read in libraries[name]} == samples, f"逐文库结果不完整：{name}")
            qualified = sorted(read["sample"] for read in libraries[name] if read["result"] == "Pass")
            row.update(qualified_library_count=len(qualified), qualified_libraries=",".join(qualified))
            if row["result"] == "Pass":
                require(arms is not None, f"Pass 双臂与提交不一致：{name}；不自动改变或接受另一个双臂组合")
                require(qualified and number(score["numLibraries"], True) == len(qualified), f"Pass 的文库支持数与 reads.csv 不一致：{name}")
                require(0 <= number(score["precision"]) <= 100, f"Pass 精准度无效：{name}")
        # 所有来源以原双臂分组，Fail/未评分只贡献预测来源，不参与代表排序。
        key = (row["chrom"], row["strand"], *(row[field] for field in GROUP_FIELDS[2:]))
        groups[key].append(row)

    summaries = []
    for group_number, key in enumerate(sorted(groups), 1):
        members = groups[key]
        require(max(number(r["source_start"], True) for r in members) <= min(number(r["source_end"], True) for r in members), "原预测前体不重叠，不能归组")
        for row in members:
            row["group_number"] = group_number
        passed = [row for row in members if row["result"] == "Pass"]
        counts = Counter(row["result"] for row in members)
        summaries.append(dict(group_number=group_number, **{field: members[0][field] for field in GROUP_FIELDS},
                              predicted_by=",".join(tool for tool in TOOL_CODES if tool in tool_set(members)),
                              passed_by=",".join(tool for tool in TOOL_CODES if tool in tool_set(passed)),
                              name_prefix=prefix(tool_set(members)), submitted_count=len(members), pass_count=len(passed),
                              fail_count=counts["Fail"], not_scored_count=counts["NOT_SCORED"],
                              candidate_ids=",".join(sorted(row["mirscore_id"] for row in members))))
    rows = sorted(metadata.values(), key=lambda row: row["mirscore_id"])
    fields = list(dict.fromkeys([*rows[0], *EXTRA_FIELDS, *(field for score in scores.values() for field in score if field != "name")]))
    write_table(results / names[0], fields, rows)
    write_table(results / names[1], LIBRARY_FIELDS, sorted((read for values in libraries.values() for read in values), key=lambda r: (r["mirscore_id"], r["sample"])))
    write_table(results / names[2], GROUP_SUMMARY, summaries)
    (results / "02_SHA256SUMS").write_text("".join(f"{digest(results / name)}  {name}\n" for name in names))
    print(f"02 完成：{len(rows)} 条提交 → {len(summaries)} 个原前体重叠且双臂相同的组合；{dict(Counter(r['result'] for r in rows))}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results-dir", type=Path)
    args = parser.parse_args()
    collect((args.results_dir or default_results()).resolve())
