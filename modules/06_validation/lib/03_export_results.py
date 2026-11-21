#!/usr/bin/env python3
"""03：每个同双臂组合选一条 Pass 前体，加四软件来源前缀并导出序列/PDF。"""

import argparse
import shutil
import subprocess
import tempfile
from collections import Counter, defaultdict
from html import escape
from pathlib import Path

from _common import (GROUP_FIELDS, HERE, MAP_FIELDS, TOOL_CODES, check_hashes, digest, dna,
                     group_key, indexed, number, prefix, require, table, tool_set, write_table)
from coverage_assets import resolve_coverage
from project import tool_cmd  # noqa: E402  （scripts/ 由 _common 加入 sys.path）

SUMMARY_FIELDS = ("final_name", "predicted_by", "passed_by", "representative_tools",
                  "representative_candidate", "submitted_count", "pass_count", "structure_pdf", "coverage_pdf")
FINAL_FIELDS = (*SUMMARY_FIELDS[:5], "source_ids", "original_ids", "chrom", "strand",
                "source_start", "source_end", "source_seq", "submitted_start", "submitted_end", "submitted_seq",
                "mature_start", "mature_end", "mature_seq", "other_start", "other_end", "other_seq",
                "mature_input_arm", "qualified_library_count", "qualified_libraries", "precision",
                "submitted_count", "pass_count", "structure_pdf", "coverage_pdf",
                "score_status", "tier_provisional")


def rank(row):
    """项目代表排序，不是官方总分：Pass 中文库数优先，精准度次之，编号破同分。"""
    return (-number(row["qualified_library_count"], True), -number(row["precision"]), row["mirscore_id"])


def copy_figures(row, scores_dir, stage):
    """复制所选评分记录的官方图；不拿另一前体的图替代，不重画结构。"""
    name, candidate = row["final_name"], row["mirscore_id"]
    source = scores_dir / "RNAplots/passed" / f"{candidate}_plot.pdf"
    require(source.is_file() and source.read_bytes().startswith(b"%PDF-"),
            f"代表前体结构 PDF 缺失或损坏：{source}；不改选低排名前体，请检查绘图依赖/日志")
    structure = stage / "pdf" / f"{name}.structure.pdf"
    shutil.copy2(source, structure)
    row["structure_pdf"] = "pdf/" + structure.name
    audit = [dict(final_name=name, mirscore_id=candidate, figure="structure", source=str(source.resolve()),
                  exported=row["structure_pdf"], sha256=digest(structure), status="EXPORTED")]
    coverage = resolve_coverage(scores_dir / "strucVis/passed", candidate)
    target = stage / "pdf" / f"{name}.coverage.pdf"
    if coverage is not None:
        if coverage.suffix == ".pdf":
            shutil.copy2(coverage, target)
        else:
            result = subprocess.run(tool_cmd("mirna-mirscore", "ps2pdf", coverage.resolve(), target.resolve()),
                                    capture_output=True, text=True)
            require(result.returncode == 0, f"覆盖图转换失败：{coverage}；{result.stderr}")
    if coverage is None:
        coverage = scores_dir / "strucVis/passed" / f"{candidate}.pdf"
    if target.is_file():
        require(target.read_bytes().startswith(b"%PDF-"), f"覆盖 PDF 损坏：{target}")
        row["coverage_pdf"] = "pdf/" + target.name
    else:
        row["coverage_pdf"] = ""
    audit.append(dict(final_name=name, mirscore_id=candidate, figure="coverage", source=str(coverage.resolve()),
                      exported=row["coverage_pdf"], sha256=digest(target) if target.is_file() else "",
                      status="EXPORTED" if target.is_file() else "NOT_AVAILABLE"))
    return audit


def report(path, selected):
    """显示所选代表及其来源，图内原候选编号由对照表解释，不改官方 PDF。"""
    rows = []
    for row in selected:
        figures = f'<a href="{escape(row["structure_pdf"])}">结构 PDF</a>'
        if row["coverage_pdf"]:
            figures += f' · <a href="{escape(row["coverage_pdf"])}">覆盖 PDF</a>'
        rows.append("<tr>" + "".join(f"<td>{escape(str(row[field]))}</td>" for field in (
            "final_name", "predicted_by", "passed_by", "representative_tools", "mirscore_id",
            "qualified_library_count", "precision")) + f"<td>{figures}</td></tr>")
    path.write_text('''<!doctype html><html lang="zh-CN"><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1"><title>06 通过候选代表</title>
<style>body{font:16px/1.7 system-ui,sans-serif;margin:30px;color:#233b3b}h1{font-size:26px}
table{border-collapse:collapse;width:100%}td,th{padding:9px;text-align:left;border-bottom:1px solid #ccd7d7}
.table{overflow-x:auto}a{color:#166752}</style><h1>miRScore 通过候选：去重后的代表前体</h1>
<p>每个原前体重叠且双臂位置/序列完全相同的组合，只选一条 Pass 前体。
前缀表示共同预测软件，不表示这些版本都 Pass，也不表示完整前体边界相同。
先比合格文库数，再比精准度；这不是官方总分。未通过版本见 alternatives.tsv。</p>
<p>前缀：SS＝ShortStack；MR＝miRador；P2＝miRDeep-P2；SR＝sRNAminer。
前缀表示共同预测；通过来源和所选代表来源分别列出，软件不参与加权。</p>
<p>FASTA 是实际评分序列；原预测边界保留在表中。PDF 保留官方图内编号和颜色，
最终成熟臂身份以结果表为准（官方可能按丰度互换 mature/star）。</p>''' +
                    ('<div class="table"><table><thead><tr><th>名称</th><th>共同预测</th><th>通过来源</th>'
                     '<th>代表来源</th><th>评分编号</th><th>合格文库数</th><th>精准度 %</th><th>图</th>'
                     '</tr></thead><tbody>' + "".join(rows) + '</tbody></table></div>' if rows else
                     '<p>这一轮没有 Pass 候选，未导出代表序列。</p>'), encoding="utf-8")


def export(results):
    out = results / "final"
    require(not out.exists(), f"已有最终输出，不覆盖：{out}")
    names = ("02_candidate_scores.tsv", "02_library_scores.tsv", "02_groups.tsv")
    check_hashes(results, "02_SHA256SUMS", names)
    rows = table(results / names[0], (*MAP_FIELDS, *GROUP_FIELDS, "result", "duplex_verified", "qualified_library_count", "precision"))
    require(rows, "02 来源评分表为空")
    indexed(rows, "mirscore_id")
    groups = defaultdict(list)
    for row in rows:
        require(row["result"] in ("Pass", "Fail", "NOT_SCORED"), "02 评分状态无效")
        # 改进 M4：显式 score_status，NOT_SCORED（未进入评分/缺文库）不得与 Fail 混计。
        row["score_status"] = row["result"]
        groups[group_key(row)].append(row)
    selected, alternatives = [], []
    for key in sorted(groups):
        members = groups[key]
        passed = [row for row in members if row["result"] == "Pass"]
        for row in passed:
            require(row["duplex_verified"] == "YES", "Pass 双臂没有与原预测核对")
        winner = min(passed, key=rank) if passed else None
        name = f"{prefix(tool_set(members))}_{len(selected) + 1:06d}" if winner else ""
        for row in members:
            row.update(final_name=name, selection="SELECTED" if row is winner else "NOT_SELECTED")
            alternatives.append(row)
        if winner:
            winner.update(predicted_by=",".join(t for t in TOOL_CODES if t in tool_set(members)),
                          passed_by=",".join(t for t in TOOL_CODES if t in tool_set(passed)),
                          representative_tools=winner["tools"], representative_candidate=winner["mirscore_id"],
                          submitted_count=len(members), pass_count=len(passed))
            # 改进 M1：暂定分层；06b 结合同源与 03b 污染标记给出最终 tier。
            # Tier1_provisional：Pass + 双臂核对 + ≥2 款软件共同预测；Tier2_provisional：Pass 但仅 1 款软件。
            winner["tier_provisional"] = "Tier1" if len(tool_set(members)) >= 2 else "Tier2"
            selected.append(winner)
    with tempfile.TemporaryDirectory(prefix=".final-", dir=results) as temporary:
        stage = Path(temporary)
        (stage / "pdf").mkdir()
        audits = [audit for row in selected for audit in copy_figures(row, results / "mirscore", stage)]
        fields = list(dict.fromkeys([*SUMMARY_FIELDS, *(field for row in rows for field in row)]))
        write_table(stage / "representatives.tsv", FINAL_FIELDS, selected)
        write_table(stage / "alternatives.tsv", fields, sorted(alternatives, key=lambda r: r["mirscore_id"]))
        for filename, field in (("precursors.fa", "submitted_seq"), ("mature.fa", "mature_seq"), ("other_arm.fa", "other_seq")):
            (stage / filename).write_text("".join(f">{row['final_name']}\n{dna(row[field])}\n" for row in selected))
        write_table(stage / "PDF_MAP.tsv", ("final_name", "mirscore_id", "figure", "source", "exported", "sha256", "status"), audits)
        counts = Counter(row["result"] for row in rows)
        (stage / "SUMMARY.txt").write_text(
            f"评分提交：{len(rows)}\nPass：{counts['Pass']}\nFail：{counts['Fail']}\n未评分（NOT_SCORED，不计入 Fail）：{counts['NOT_SCORED']}\n"
            f"暂定 Tier1（≥2 软件）：{sum(r['tier_provisional'] == 'Tier1' for r in selected)}；"
            f"暂定 Tier2：{sum(r['tier_provisional'] == 'Tier2' for r in selected)}\n"
            f"同双臂组合：{len(groups)}\n去重后通过代表：{len(selected)}\n"
            "选择：Pass 中合格文库数降序 → precision 降序 → 评分编号升序。\n"
            "软件不参与加权；前缀表示共同预测，不等于全部来源通过。\n"
            "前缀：SS=ShortStack；MR=miRador；P2=miRDeep-P2；SR=sRNAminer。\n"
            "前体序列为实际评分窗口，不宣称为真实分子加工末端；Pass 不是实验功能确认。\n")
        report(stage / "report.html", selected)
        stage.rename(out)
    print(f"03 完成：{counts['Pass']} 条 Pass → {len(selected)} 条代表前体；序列、名称与结构 PDF 一一对应。")
    print(f"最终输出：{out}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results-dir", type=Path)
    args = parser.parse_args()
    from _common import default_results
    export((args.results_dir or default_results()).resolve())
