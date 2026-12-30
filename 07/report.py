"""只将 07 表格和样本标签嵌入本地 HTML，不依赖联网。"""
from collections import defaultdict
from pathlib import Path
import json
from tables import write


def competing(hit):
    """本模型与至少一个直接邻居均有效。失败的中间节点不连接两个远端模型。"""
    return (int(hit["unscored_count"]) == 0 and int(hit["replicated_count"]) > 1
            and hit["duplex_id"] in hit["replicated_ids"].split(","))


def render(path, features, links, counts, summary, scope):
    by_seq = defaultdict(list)
    for h in links:
        by_seq[h["sequence_id"]].append(h)
    samples = [r["sample"] for r in summary]
    rows, edges = [], []
    for sid,r in features.items():
        hits = by_seq[sid]
        # 06c 的 candidate_count 含自身。链式冲突允许邻居分属不同的暂定位点。
        near = [h for h in hits if int(h["candidate_count"]) > 1]
        active = {h["duplex_id"] for h in near if competing(h)}
        chains = {h["conflict_id"] for h in near if h["conflict_id"]}
        if near:
            edges.append(dict(sequence_id=sid,sequence=r["sequence"],sequence_grade=r["sequence_grade"],
                              adjacent_models=",".join(sorted({h["duplex_id"] for h in near})),
                              competing_models=",".join(sorted(active)),conflict_ids=",".join(sorted(chains))))
        rows.append(dict(**r, hits=hits, counts=[int(counts[sid][s]) for s in samples],
                         boundary=bool(near), competing=bool(active), chain=bool(chains)))
    write(Path(path).with_name("boundary.tsv"), edges,
          "sequence_id sequence sequence_grade adjacent_models competing_models conflict_ids".split())
    data = json.dumps(dict(rows=rows, summary=summary, scope=scope),
                      ensure_ascii=False, separators=(",",":")).replace("<",r"\u003c")
    html = Path(__file__).with_name("report.html.in").read_text(encoding="utf-8")
    with Path(path).open("x", encoding="utf-8") as out:
        out.write(html.replace("__REPORT_DATA__", data))
