#!/usr/bin/env python3
"""11：按基因去重的靶基因富集最小实现（改进 H6）。

输入由本模块 lib/current_inputs.py 契约解析，默认只读复用已验收 09 主集
（157 条纯 Tier1/2，04 仅 from_03），而不是当前树下空的 modules/09_target_prediction。
  09/04_filter_differential/results/<route>/<comparison>/target_pairs.tsv  差异 miRNA 的靶标组合
  09/03_integrate/results/final/target_pairs.tsv                          全部可预测靶标（targetable universe）
  可选 --term2gene（默认 $MIRNA_TERM2GENE）：两列 TSV term_id<TAB>gene_id[<TAB>term_name]，如 eggNOG-mapper 导出的 GO/KEGG
输出写在本树 modules/11_enrichment_validation/results/，不写入官方或冻结树：
  <route>/<comparison>/foreground_{all,UP,DOWN}.txt、universe.txt、gene_targets.tsv
  有 TERM2GENE 时：<route>/<comparison>/enrichment_{all,UP,DOWN}.tsv（超几何检验 + BH）
  SUMMARY.tsv、README.txt、sources.json、complete.done
规则：转录本先映射到 gene_id 去重（避免多异构体重复计数）；universe 为可预测靶基因，不用全基因组背景；
  只处理契约允许的差异路线与比较；--evidence-tier 可只保留指定证据层级（如 multi_tool）。
本实现尚未生成 validation_priority.tsv（需结合降解组 evidence_tier 与 DE，见模块说明文档）。
"""
import argparse
import csv
import json
import math
import os
import sys
from collections import defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from current_inputs import InputContractError, load_input_contract  # noqa: E402

def fail(msg):
    sys.exit(f"11 富集停止：{msg}")


def sha256(path):
    import hashlib
    digest = hashlib.sha256()
    with open(str(path), "rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def read(path):
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def gene(row):
    return row.get("gene_id") or row.get("transcript_id", "")


def logc(n, k):
    return math.lgamma(n + 1) - math.lgamma(k + 1) - math.lgamma(n - k + 1)


def hyper_sf(k, N, K, n):
    from scientific_completion import hyper_sf as implementation
    return implementation(k, N, K, n)


def bh(pvalues):
    m = len(pvalues)
    order = sorted(range(m), key=lambda i: pvalues[i])
    q, prev = [0.0] * m, 1.0
    for rank, i in reversed(list(enumerate(order, 1))):
        prev = min(prev, pvalues[i] * m / rank)
        q[i] = prev
    return q


def enrich(fg, universe, term2gene, names, min_size=3):
    from scientific_completion import ora
    return ora(fg, universe, term2gene, names, min_size)


def write(path, fields, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        w = csv.DictWriter(handle, fields, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--root", type=Path, default=None)
    p.add_argument("--module-dir", type=Path, default=None)
    p.add_argument("--config", type=Path, default=None)
    p.add_argument("--term2gene", default=os.environ.get("MIRNA_TERM2GENE", ""))
    p.add_argument("--evidence-tier", default="", help="逗号分隔，如 multi_tool；空=全部")
    a = p.parse_args(argv)
    try:
        contract = load_input_contract(
            module_dir=a.module_dir, root=a.root, config_file=a.config, require_exists=True
        )
    except InputContractError as error:
        fail("输入契约核验失败：%s" % error)
    out_root = Path(a.root or contract.root)
    out = out_root / "modules/11_enrichment_validation/results"
    identity=out_root/'config/mainline.json'
    if identity.is_file() and json.loads(identity.read_text()).get('status')=='published':
        fail('拒绝在冻结发布树生成11结果')
    linked = contract.differential
    all_pairs = contract.integrate / "final" / "target_pairs.tsv"
    tiers = {t for t in a.evidence_tier.split(",") if t}
    keep = (lambda r: not tiers or r.get("evidence_tier", "prediction_only") in tiers)
    universe = {gene(r) for r in read(all_pairs) if keep(r) and gene(r)}
    if not universe:
        fail("universe 为空：%s" % all_pairs)
    term2gene, names = defaultdict(set), {}
    term2gene_digest = None
    if a.term2gene:
        term_path = Path(a.term2gene)
        if not term_path.is_file():
            fail(f"MIRNA_TERM2GENE 不存在：{a.term2gene}")
        term2gene_digest = sha256(term_path)
        with open(term_path) as handle:
            for line in handle:
                cols = line.rstrip("\n").split("\t")
                if len(cols) >= 2 and not line.startswith("#"):
                    term2gene[cols[0]].add(cols[1])
                    if len(cols) >= 3:
                        names[cols[0]] = cols[2]
    out.mkdir(parents=True, exist_ok=True)
    (out / "complete.done").unlink(missing_ok=True)
    (out / "universe.txt").write_text("\n".join(sorted(universe)) + "\n")
    summary = []
    written_pairs = {}
    for route in contract.routes:
        route_dir = linked / route
        for comparison in contract.comparisons:
            folder = route_dir / comparison
            pairs_path = folder / "target_pairs.tsv"
            if not pairs_path.is_file():
                fail("缺少契约比较结果：%s" % pairs_path)
            rows = [r for r in read(pairs_path) if keep(r)]
            dest = out / route / comparison
            by_gene = defaultdict(lambda: dict(mirnas=set(), directions=set(), transcripts=set()))
            for r in rows:
                g = gene(r)
                if not g:
                    continue
                by_gene[g]["mirnas"].add(r.get("feature_id") or r.get("mature_id", ""))
                by_gene[g]["directions"].add(r.get("direction", ""))
                by_gene[g]["transcripts"].add(r.get("transcript_id", ""))
            write(dest / "gene_targets.tsv", ["gene_id", "n_mirnas", "mirnas", "mirna_directions", "n_transcripts"],
                  [dict(gene_id=g, n_mirnas=len(v["mirnas"]), mirnas=";".join(sorted(v["mirnas"])),
                        mirna_directions=";".join(sorted(v["directions"])), n_transcripts=len(v["transcripts"]))
                   for g, v in sorted(by_gene.items())])
            (dest / "universe.txt").write_text("\n".join(sorted(universe)) + "\n")
            for label, sel in (("all", None), ("UP", "UP"), ("DOWN", "DOWN")):
                fg = {g for g, v in by_gene.items() if sel is None or sel in v["directions"]} & universe
                (dest / f"foreground_{label}.txt").write_text("\n".join(sorted(fg)) + ("\n" if fg else ""))
                n_sig = ""
                if term2gene:
                    res = enrich(fg, universe, term2gene, names)
                    write(dest / f"enrichment_{label}.tsv", ["term_id", "term_name", "foreground_hits", "foreground_size",
                          "term_size_in_universe", "universe_size", "pvalue", "padj_BH", "genes"], res)
                    n_sig = sum(r["padj_BH"] < 0.05 for r in res)
                summary.append(dict(route=route, comparison=comparison, set=label, foreground_genes=len(fg),
                                    universe_genes=len(universe), terms_padj_lt_0_05=n_sig if term2gene else "NO_TERM2GENE"))
            written_pairs["%s/%s" % (route, comparison)] = sha256(pairs_path)
    if not summary:
        fail("没有写出任何 foreground 集合")
    write(out / "SUMMARY.tsv", ["route", "comparison", "set", "foreground_genes", "universe_genes", "terms_padj_lt_0_05"], summary)
    sources = {
        "input_contract": reference_payload(contract),
        "universe_genes": len(universe),
        "evidence_tier": sorted(tiers) if tiers else "all",
        "term2gene": str(Path(a.term2gene).resolve()) if a.term2gene else None,
        "term2gene_sha256": term2gene_digest,
        "integrate_target_pairs_sha256": sha256(all_pairs),
        "comparison_target_pairs_sha256": written_pairs,
        "analysis_mark": "preliminary",
        "umi": "UNKNOWN",
        "adapter": "AUTO",
        "note": "MINIMAL gene-level enrichment; universe 为 09/03 可预测靶基因，不用全基因组背景。未提供 TERM2GENE 时只导出基因列表。尚未实现 validation_priority.tsv。",
    }
    (out / "sources.json").write_text(json.dumps(sources, ensure_ascii=False, indent=2) + "\n")
    (out / "README.txt").write_text(
        "foreground_*.txt：差异 miRNA 靶基因（gene 级去重）；universe.txt：09/03 全部可预测靶基因。\n"
        + ("已用 TERM2GENE 做超几何检验 + BH：" + a.term2gene + "\n" if term2gene else
           "未提供 MIRNA_TERM2GENE：仅导出列表，可直接用于 clusterProfiler::enricher(universe=...) 或 eggNOG/KEGG 在线工具。\n")
        + (f"证据层级过滤：{','.join(sorted(tiers))}\n" if tiers else "证据层级：全部\n")
        + "输入契约：已验收 09 主集（157 条、仅 from_03），哈希见 sources.json。UMI 未知、接头 AUTO，结果保留 preliminary 限制。\n"
        + "尚未实现 validation_priority.tsv。\n"
    )
    (out / "complete.done").write_text("gene_level_enrichment_minimal\n")
    print(f"11 完成：{len(summary)} 个集合 → {out}")
    return 0


def reference_payload(contract):
    from current_inputs import reference_identity
    return reference_identity(contract)


if __name__ == "__main__":
    sys.exit(main())
