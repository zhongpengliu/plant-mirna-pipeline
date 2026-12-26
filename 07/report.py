"""只将 07 表格和样本标签嵌入本地 HTML，不依赖联网。"""
from collections import defaultdict
from pathlib import Path
import json


def render(path, features, links, counts, summary):
    by_seq = defaultdict(list)
    members = defaultdict(set)
    for h in links:
        by_seq[h["sequence_id"]].append(h)
        members[h["locus_id"]].add(h["duplex_id"])
    samples = [r["sample"] for r in summary]
    rows = []
    for sid,r in features.items():
        hits = by_seq[sid]
        rows.append(dict(**r, hits=hits, counts=[int(counts[sid][s]) for s in samples],
                         boundary=any(len(members[h["locus_id"]])>1 for h in hits)))
    data = json.dumps(dict(rows=rows, summary=summary),
                      ensure_ascii=False, separators=(",",":")).replace("<",r"\u003c")
    html = Path(__file__).with_name("report.html.in").read_text(encoding="utf-8")
    with Path(path).open("x", encoding="utf-8") as out:
        out.write(html.replace("__REPORT_DATA__", data))
