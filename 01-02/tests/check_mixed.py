"""在临时目录跑真实工具，故意破坏合成样本，验证同批其他样本能放行。"""
import csv
import gzip
import random
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path.cwd()
PANEL = (ROOT/"references/plant_mature.fa").read_text().splitlines()[1::2]
# 选取公开库中的序列，避免与真实批次绑定。
AD = (ROOT/"references/known_adapters.fa").read_text().splitlines()[1]


def simulate(folder):
    rng = random.Random(613)
    def dna(n):
        return "".join(rng.choices("ACGT", k=n))
    modes = {"plain":"auto", "declared":"fixed_adapter", "conflict":"auto", "four":"fixed_adapter_4N",
             "suspect":"auto", "umi":"umi", "missing":"auto", "broken":"auto", "unresolved":"auto",
             "removed":"adapter_removed", "short":"adapter_removed", "damaged":"adapter_removed",
             "mismatch":"adapter_removed"}
    with (folder/"samples.tsv").open("x") as f:
        print("sample","group","replicate","fastq","library_mode","adapter_3p",sep="\t",file=f)
        for i,(name,mode) in enumerate(modes.items()):
            declared = AD if name in ("declared","four") else ("CATGACTCAATCCGT" if name=="conflict" else "auto")
            print(name,"G",i+1,name+".fq.gz",mode,declared,sep="\t",file=f)
            raw = folder/(name+".fq.gz")
            if name=="missing":
                continue
            if name=="broken":
                raw.write_bytes(b"not a gzip file")
                continue
            with gzip.open(raw,"wt") as f2:
                for j in range(14000):
                    seq = rng.choice(PANEL) if j%3==0 else dna(rng.randint(19,24))
                    if name in ("four","suspect"):
                        seq = dna(4)+seq+dna(4)
                    if name=="short":
                        seq = dna(15)
                    elif name=="unresolved":
                        seq = dna(51)
                    elif mode != "adapter_removed":
                        seq = (seq+AD+dna(20))[:51]
                    q = ("#" if j%501==0 else "I")+"I"*(len(seq)-1)
                    if name=="declared" and j%41==1:
                        q = "9"+q[1:]  # Phred+33 下 Q24，模拟剪切后仍能直接判定的编码。
                    f2.write(f"@I:1:F:2:1101:1:{j}\n{seq}\n+\n{q}\n")


def check(folder):
    (folder/"references").symlink_to(ROOT/"references")
    (folder/"tools").symlink_to(ROOT/"tools")
    (folder/"library_profile.toml").write_text('raw_dir="."\nmature_panel="references/plant_mature.fa"\n'
        'library_mode="auto"\nadapter_3p="auto"\noverlap=8\nerror_rate=0.1\n'
        'min_length=18\nmax_length=30\nmax_aer=0.005\n')
    simulate(folder)
    def run(script,*args):
        result = subprocess.run([sys.executable,"-B",ROOT/"scripts"/(script+".py"),*args],cwd=folder,
                                stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True)
        print(script, *args, result.stdout if result.returncode else result.stdout[-1300:], flush=True)
        result.check_returncode()
    run("01a_raw_qc")
    # 只有刻意缺失和损坏的原始文件应在此处被隔离。
    failures = (folder/"01a_raw_qc/failures.tsv").read_text()
    assert {r["sample"] for r in csv.DictReader(failures.splitlines(),delimiter="\t")} == {"missing","broken"}, failures
    assert "Per tile sequence quality" not in (folder/"01a_raw_qc/fastqc_modules.tsv").read_text()
    run("01b_predict")
    assert (folder/"01b_prediction/plain/pred.log").is_file()
    run("01b_validate","B")
    run("01b_validate","C")
    run("02a_clean")
    work = folder/"02a_clean/cleandata"
    # 02b 前移走一个合成文件，02c 前只更改一个合成质量字符。
    (work/"damaged.clean.fq.gz").rename(folder/"saved.fq.gz")
    run("02b_clean_qc")
    from zipfile import ZipFile
    print((folder/"02b_clean_qc/qc_summary.tsv").read_text())
    with ZipFile(folder/"02b_clean_qc/fastqc/plain.clean_fastqc.zip") as archive:
        qc_data = archive.read("plain.clean_fastqc/fastqc_data.txt").decode().splitlines()
    print("FastQC", [s for s in qc_data if s.startswith(("Encoding","1\t",">>Per base sequence quality"))][:3])
    path = work/"mismatch.clean.fq.gz"
    with gzip.open(path,"rb") as f:
        contents = f.read().replace(b"\n+\nI",b"\n+\nH",1)
    with gzip.open(path,"wb") as f:
        f.write(contents)
    run("02c_retention")
    print((folder/"02c_retention/summary.tsv").read_text())
    with (folder/"release.tsv").open() as f:
        rows = list(csv.DictReader(f,delimiter="\t"))
    for row in rows:
        print(row["sample"],row["status"],row["reason"],row["decision"],row["clean_fastq"])
    expected = {"plain","declared","four","removed"}
    assert len(rows)==13
    assert {r["status"] for r in rows} == {"PASS", "FAIL"}
    assert {r["sample"] for r in rows if r["status"]=="PASS"}==expected
    assert {p.name for p in (folder/"Cleandata").iterdir()}=={s+".clean.fq.gz" for s in expected}
    for row in rows:
        if row["sample"] in expected:
            assert (folder/row["clean_fastq"]).is_file()
        else:
            assert row["clean_fastq"]=="-" and row["reason"]!="-"
    checks = {r["sample"]:r for r in rows}
    with (folder/"01b_validation/adapters.tsv").open() as f:
        decisions = {r["sample"]:r for r in csv.DictReader(f,delimiter="\t")}
    assert "DECLARED_ADAPTER_CONFLICT" == decisions["conflict"]["reason"]
    assert checks["four"]["decision"]=="confirmed_4N"
    assert "SUSPECT_4N" in checks["suspect"]["reason"]
    assert checks["plain"]["adapter_3p"]==AD
    assert "plain\tFASTQC_ENCODING" in (folder/"02c_retention/diagnostics.tsv").read_text()
    assert all(checks[s]["reason"]=="-" for s in expected)
    assert checks["declared"]["status"]=="PASS"
    run("02_report")
    assert (folder/"02_report/index.html").stat().st_size>1000
    with (folder/"02_report/summary.tsv").open() as f:
        report = list(csv.DictReader(f, delimiter="\t"))
    assert {r["sample"] for r in report[1:]} == expected
    assert int(report[0]["clean"]) == sum(int(checks[k]["clean"]) for k in expected)
    # 重新提交必须在已有输出处停止。
    saved = (folder/"release.tsv").read_bytes()
    result = subprocess.run([sys.executable,"-B",ROOT/"scripts/02c_retention.py"],cwd=folder,
                            stdout=subprocess.PIPE, stderr=subprocess.STDOUT,text=True)
    assert result.returncode != 0 and "FileExistsError" in result.stdout
    assert (folder/"release.tsv").read_bytes() == saved
    print("PASS: mixed batch, 4 released, 9 isolated")


if __name__=="__main__":
    with tempfile.TemporaryDirectory() as tmp:
        check(Path(tmp))
