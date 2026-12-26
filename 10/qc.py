"""10a 单库降解组清洗。参数与本项目历史版一致，不改 5′ 端，不去重。"""
from pathlib import Path
from subprocess import run
import sys
import json
from pare_io import libraries, newdir, table

name = sys.argv[1]
lib = libraries()[name]
source = Path(lib["fastq"])
if not source.is_file():
    raise FileNotFoundError(source)
out = newdir(Path("10a") / name)
fastq = out / f"{name}.clean.fq.gz"
adapter = lib["adapter"]
trim = ["--disable_adapter_trimming"] if adapter == "REMOVED" else ["--adapter_sequence", adapter]
run(["fastqc", "--quiet", "-o", out, source], check=True)
run(["fastp", "--in1", source, "--out1", fastq, "--html", out / f"{name}.fastp.html",
     "--json", out / f"{name}.fastp.json", "--thread", "6", "--qualified_quality_phred", "15",
     "--unqualified_percent_limit", "40", "--n_base_limit", "0", "--length_required", "15",
     "--disable_trim_poly_g", "--dont_overwrite", *trim], check=True)
run(["fastqc", "--quiet", "-o", out, fastq], check=True)
report = json.loads((out / f"{name}.fastp.json").read_text())
raw, clean = (report["summary"][k]["total_reads"] for k in ("before_filtering","after_filtering"))
if not 0 < clean <= raw:
    raise ValueError(f"{name} 文库为空或计数异常")
table(out / "summary.tsv", [dict(library=name, group=lib["group"], raw=raw, clean=clean,
     adapter=adapter, trimmed=report.get("adapter_cutting", {}).get("adapter_trimmed_reads", 0),
     umi=lib["umi"], structure=lib["structure"])])
print(name, raw, clean)
