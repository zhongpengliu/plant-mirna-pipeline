"""10c 在独立目录运行 UEA Workbench 4.7_update。两轮检验日志与 CSV，防止内部报错被当作成功。"""
from pathlib import Path
import csv
import re
import shutil
import subprocess
import sys
import math
from pare_io import libraries, newdir, rows, indexed, fasta, table, check_library

lib = sys.argv[1]
src = Path("10b") / lib
meta, = rows(src / "summary.tsv")
check_library(meta, libraries()[lib])
ref = Path("../09/09a").resolve()
guides = indexed(rows(ref / "mirnas.tsv"), "tool_id")
mature = list(fasta(ref / "mature.fa"))
if len(mature) != len(guides) or {k:v["sequence"] for k,v in guides.items()} != dict(mature):
    raise ValueError("成熟序列与查询表不一致")
lengths = [len(g["sequence"]) for g in guides.values()]
if min(lengths) < 19 or max(lengths) > 24:
    raise ValueError("当前 Workbench 规则经验证的查询长度为 19–24 nt，禁止隐式丢弃范围外序列")
bundle = Path(Path("workbench.txt").read_text().strip()).expanduser().resolve()
out = newdir(Path("10c") / lib).resolve()
work = out / "runtime"
work.mkdir()
shutil.copyfile(bundle / "ServerWorkbench.jar", work / "ServerWorkbench.jar")
for folder in ("data","ExeFiles"):
    (work / folder).symlink_to(bundle / folder, target_is_directory=True)
rules = out / "allen.cfg"
shutil.copyfile(bundle / "data/default_params/paresnip2_allen.cfg", rules)
params = out / "parameters.txt"
params.write_text(f"""use_transcriptome=true
use_genome_gff=false
include_UTR=true
align_sRNAs=false
use_conservation_filter=false
use_mfe_filter=true
mfe_filter_cutoff=0.7
use_p_value=true
p_value_cutoff=0.05
filter_low_complexity_seqs=false
category_0=true
category_1=true
category_2=true
category_3=true
category_4=false
number_of_threads=16
min_sRNA_abundance=1
min_sRNA_length={min(lengths)}
max_sRNA_length={max(lengths)}
min_fragment_length={meta['min_nt']}
max_fragment_length={meta['max_nt']}
""")
official = out / "official"
official.mkdir()
log = out / "engine.log"
with log.open("x") as f:
    subprocess.run(["java", "-Xmx96g", "-Djava.awt.headless=true", "-jar", "ServerWorkbench.jar",
                    "-tool", "paresnip2", "-parameters", params, "-targeting_rules", rules,
                    "-srna_files", ref / "mature.fa", "-pare_files", (src / f"{lib}.fa").resolve(),
                    "-reference", ref / "transcripts.fa", "-output_dir", official],
                   cwd=work, stdout=f, stderr=subprocess.STDOUT, check=True)
if re.search(r"Exception|OutOfMemoryError|NoClassDefFoundError|Something went wrong|\bSEVERE\b",
             log.read_text(errors="replace")):
    raise ValueError(f"检查引擎日志 {log}")
info = (official / "filtered_seqs_info.txt").read_text()
numbers = re.findall(r"Total number of valid [^:\n]+ sequences:\s*(\d+)", info)
if list(map(int, numbers)) != [len(guides),int(meta["distinct"])]:
    raise ValueError(f"检查两个输入的有效序列数量 {numbers}，详见 {official}")
report, = official.glob("*.csv")
seen = set()
with report.open(encoding="utf-8-sig", newline="") as f:
    parser = csv.DictReader(f, strict=True)
    required = {"Record ID","Short Read ID","Gene ID","Category","Cleavage Position","Fragment Abundance",
                "Weighted Fragment Abundance","Duplex","Alignment Score","MFE Ratio","p-value"}
    if not required.issubset(parser.fieldnames or []):
        raise ValueError("PAREsnip2 输出缺列")
    for r in parser:
        ident = r["Record ID"]
        if not ident or ident in seen or None in r or None in r.values():
            raise ValueError("CSV 损坏或记录编号重复")
        fields = [float(r[k]) for k in r if k not in {"Record ID","Short Read ID","Gene ID","Duplex"}]
        if (not all(map(math.isfinite, fields)) or int(r["Category"]) not in range(4)
                or float(r["MFE Ratio"]) < 0.7 or not 0 <= float(r["p-value"]) <= 0.05
                or float(r["Alignment Score"]) > 4):
            raise ValueError(f"配对或筛选条件异常 {ident}")
        seen.add(ident)
table(out / "summary.tsv", [dict(library=lib, queries=len(guides), tag_types=meta["distinct"], records=len(seen))])
print(lib, len(guides), len(seen))
