#!/usr/bin/env python3
"""01c miRTrace：准备输入（prepare）与逐样本汇总（summarize）。miRTrace 本身由 steps/01_mirtrace.sh 调用。

  prepare OUTDIR    写 OUTDIR/mirtrace_config.csv（每样本 FASTQ、样本名、3' 接头），
                    打印 "协议<TAB>物种<TAB>heap_mb<TAB>custom_db_folder" 供步骤脚本读取
  summarize OUTDIR  读 OUTDIR/mirtrace/mirtrace-results.json，写 OUTDIR/mirtrace_summary.tsv 并打印

协议与接头只取自 01b 的 library_structure.json（scripts/library_structure.py），参数只取自 config.yaml 的 mirtrace 段。
"""
import argparse
import csv
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "scripts"))
import library_structure  # noqa: E402
from pipeline_config import load_checked, mirtrace_settings  # noqa: E402
from project import load_samples  # noqa: E402

PROTOCOLS = ("illumina", "qiaseq", "nextflex", "cats")
RNA_TYPES = ("miRNA", "rRNA", "tRNA", "artifact", "unknown")          # statsRNAType 的顺序
QC_STATUS = ("low_phred", "low_complexity", "shorter_than_18", "adapter_not_detected", "passed")   # statsQC 的顺序
FIELDS = ("sample", "reads", "passed_pct", "adapter_not_detected_pct", "short_pct", "length_peak_nt",
          "mirna_pct", "rrna_pct", "trna_pct", "artifact_pct", "unknown_pct", "mirna_hairpins",
          "clade_reads", "unexpected_clade_pct", "flags",
          "qc_passed_reads", "unique_qc_passed_sequences", "rna_type_total_reads",
          "clade_informative_reads", "clade_informative_pct_all_input",
          "unexpected_clade_reads", "unexpected_clade_pct_all_input",
          "unexpected_clade_pct_clade_informative",
          *tuple(f"{t.lower()}_reads" for t in RNA_TYPES),
          *tuple(f"{t.lower()}_pct_all_input" for t in RNA_TYPES))


def config_rows(data, samples):
    """miRTrace --config 的行：cats 协议的接头固定为 polyA，miRTrace 不允许再写接头列。"""
    protocol = data["structure"].get("mirtrace_protocol")
    if protocol not in PROTOCOLS:
        raise ValueError(f"library_structure.json 的 mirtrace_protocol={protocol!r} 不是 miRTrace 协议（{'/'.join(PROTOCOLS)}）")
    rows = []
    for s in samples:
        if "," in s["fastq"]:
            raise ValueError(f"miRTrace 配置为逗号分隔，FASTQ 路径不能含逗号：{s['fastq']}")
        if protocol == "cats":
            rows.append([s["fastq"], s["sample"]])
            continue
        adapter = library_structure.sample_adapter(data, s["sample"])
        if not library_structure.valid_adapter(adapter):
            raise ValueError(f"样本 {s['sample']} 没有可用的 3' 接头（library_structure.json：{adapter!r}）")
        rows.append([s["fastq"], s["sample"], adapter.upper()])
    return protocol, rows


def prepare(outdir, root=ROOT):
    settings = mirtrace_settings(load_checked(root / "config/config.yaml"))
    if not settings["enabled"]:
        raise ValueError("config.yaml 的 mirtrace.enabled=false：01c 已关闭")
    samples = load_samples(root, require_fastq=True)
    protocol, rows = config_rows(library_structure.load(root, samples), samples)
    outdir.mkdir(parents=True, exist_ok=True)
    with (outdir / "mirtrace_config.csv").open("w", newline="") as handle:
        csv.writer(handle, lineterminator="\n").writerows(rows)
    return "\t".join(map(str, (protocol, settings["species"], settings["heap_mb"], settings["custom_db_folder"] or "")))


def pct(part, whole, digits=2):
    return f"{100 * part / whole:.{digits}f}" if whole else "NA"


def summarize_sample(result, clades, expected):
    st = result["stats"]
    reads = st["allSeqsCount"]
    qc = dict(zip(QC_STATUS, st["statsQC"]))
    rna = dict(zip(RNA_TYPES, st["statsRNAType"]))
    rna_total = sum(rna.values())
    lengths = st["statsLength"]
    found = {c: n for c, n in zip(clades, st["statsClades"]) if n}
    clade_total = sum(found.values())
    flags = [f"{k}: {v}" for k, v in st["qcAnalysisFlags"].items() if v not in ("ok", "unknown")]
    return {
        "sample": result["verbosename"], "reads": reads, "passed_pct": pct(qc["passed"], reads),
        "adapter_not_detected_pct": pct(qc["adapter_not_detected"], reads),
        "short_pct": pct(qc["shorter_than_18"], reads),
        "length_peak_nt": max(range(len(lengths)), key=lengths.__getitem__) if any(lengths) else "NA",
        **{f"{t.lower()}_pct": pct(rna[t], rna_total) for t in RNA_TYPES},
        # statsComplexityReadDepth[i] = 累计检出 i 个发夹时的 reads 深度，故发夹数 = 长度 − 1
        "mirna_hairpins": len(st.get("statsComplexityReadDepth") or [0]) - 1,
        "clade_reads": ";".join(f"{c}={n}" for c, n in sorted(found.items(), key=lambda x: -x[1])) or "none",
        "unexpected_clade_pct": pct(clade_total - found.get(expected, 0), clade_total) if expected else "NA",
        "flags": "; ".join(flags) or "ok",
        "qc_passed_reads": qc["passed"],
        "unique_qc_passed_sequences": st.get("uniqueQCPassedSeqsCount", "NA"),
        "rna_type_total_reads": rna_total,
        "clade_informative_reads": clade_total,
        "clade_informative_pct_all_input": pct(clade_total, reads, 6),
        "unexpected_clade_reads": clade_total - found.get(expected, 0) if expected else "NA",
        "unexpected_clade_pct_all_input": pct(clade_total-found.get(expected,0),reads,6) if expected else "NA",
        "unexpected_clade_pct_clade_informative": pct(clade_total-found.get(expected,0),clade_total,6) if expected else "NA",
        **{f"{t.lower()}_reads": rna[t] for t in RNA_TYPES},
        **{f"{t.lower()}_pct_all_input": pct(rna[t],reads,6) for t in RNA_TYPES},
    }


def summarize(outdir, root=ROOT, destination=None):
    expected = mirtrace_settings(load_checked(root / "config/config.yaml"))["expected_clade"]
    report = json.loads((outdir / "mirtrace/mirtrace-results.json").read_text())
    rows = [summarize_sample(r, report["cladeIdentifiers"], expected)
            for r in sorted(report["results"], key=lambda r: r.get("displayOrder", 0))]
    destination = Path(destination or outdir)
    destination.mkdir(parents=True, exist_ok=True)
    with (destination / "mirtrace_summary.tsv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, FIELDS, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    with (destination / "mirtrace_clades.tsv").open("w", newline="") as h:
        w = csv.writer(h, delimiter="\t", lineterminator="\n")
        w.writerow(["sample", "clade", "reads", "all_input_reads", "clade_informative_reads",
                    "pct_all_input", "pct_clade_informative", "detected_family_count",
                    "detected_family_ids", "unique_hit_sequences"])
        for r in report["results"]:
            st=r["stats"]; total=sum(st["statsClades"])
            families=st.get("foundCladeFamilies", [])
            for i,(clade,count) in enumerate(zip(report["cladeIdentifiers"],st["statsClades"])):
                fam=families[i] if i<len(families) else None
                w.writerow([r["verbosename"],clade,count,st["allSeqsCount"],total,
                            pct(count,st["allSeqsCount"],6),pct(count,total,6),
                            len(set(fam)) if fam is not None else "NA",
                            ";".join(map(str,fam)) if fam is not None else "NA", "NA"])
    (destination / "mirtrace_interpretation.txt").write_text(
        "miRTrace is an advisory cross-clade screen, not definitive contamination or species annotation.\n"
        f"Proxy reference: {report.get('species', 'see original report')}; expected clade: {expected}. "
        "osa is rice, not Ophiopogon. Low plant-miRNA flags remain unresolved warnings, not dismissed by proxy limitations.\n"
        "reads = allSeqsCount. *_pct_all_input use all input reads; "
        "*_pct_clade_informative use sum(statsClades). Zero denominators are NA.\n"
        "Legacy unexpected_clade_pct is an alias of unexpected_clade_pct_clade_informative, NOT contamination percentage.\n"
        "Legacy mirna_pct/rrna_pct/etc use sum(statsRNAType), exposed as rna_type_total_reads, not all input.\n"
        "unique_qc_passed_sequences is uniqueQCPassedSeqsCount across all QC-passed reads, "
        "not unique animal-associated sequences. Per-clade unique hit counts cannot be retrieved from this JSON (NA).\n"
        "Family counts are NOT sequence counts; read counts include multiplicity. rRNA abundance alone does not establish degradation.\n"
        "Use existing 02 clean QC/length distributions as context only; those do not establish read origin or miRNA identity.\n"
        "No reads removed. No FASTQ or original miRTrace HTML/JSON changed.\n")
    return rows, report.get("warnings") or []


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("command", choices=("prepare", "summarize"))
    parser.add_argument("outdir", type=Path)
    parser.add_argument("--summaries-out", type=Path, help="另存摘要（不覆盖原始报告或旧摘要）")
    args = parser.parse_args()
    try:
        if args.command == "prepare":
            print(prepare(args.outdir))
            return
        rows, warnings = summarize(args.outdir, destination=args.summaries_out)
        print("\t".join(FIELDS))
        for row in rows:
            print("\t".join(str(row[f]) for f in FIELDS))
        for w in warnings:
            print(f"miRTrace 警告：{w}", file=sys.stderr)
    except (OSError, ValueError, KeyError) as error:
        sys.exit(f"01c 错误：{error}")


if __name__ == "__main__":
    main()
