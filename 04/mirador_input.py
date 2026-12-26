"""按旧版参数给每次 miRador 预测准备独立的程序、索引链接和配置。"""
import configparser
import shutil
import subprocess
import sys
import tomllib
from pathlib import Path


def configure(out):
    resources = tomllib.loads(Path("resources.toml").read_text())
    source = Path(resources["mirador_source"])
    work = out / "work"
    for folder in ("miRador", "miRBase", "drawPrecursor"):
        shutil.copytree(source / folder, work / folder)
    # 复用此前验证的并行调度补丁。保留官方逐库筛选和联合注释。
    subprocess.run(["patch", "-s", "-F", "0", "--batch", "--forward",
                    work / "miRador/miRador.py", "compat/miRador.patch"], check=True)
    shutil.copy("compat/process_libraries.py", work / "miRador")
    inputs = Path.cwd() / "inputs"
    index = work / "genome/bowtieIndex"
    index.mkdir(parents=True)
    suffix = "ebwtl" if (inputs / "genome.fa.1.ebwtl").is_file() else "ebwt"
    for part in ("1", "2", "3", "4", "rev.1", "rev.2"):
        path = inputs / f"genome.fa.{part}.{suffix}"
        (index / f"genome.{part}.{suffix}").symlink_to(path.resolve(strict=True))

    names = (out / "libraries.txt").read_text().splitlines()
    files = [str(inputs / "reads" / f"{s}_trimmed.fq") for s in names]
    cfg = configparser.ConfigParser(interpolation=None)
    cfg.optionxform = str
    cfg.read(source / "miRador.ini")
    cfg["Genome"]["genomeFilename"] = str(inputs / "genome.fa")
    cfg["EInverted"].update(runEInvertedFlag="1", einvertedPresets="medium")
    cfg["Advanced"]["RPMThreshold"] = "0"
    cfg["Libraries"].update(libFilenamesList=",".join(files), libFolder="", normalizeBy="all")
    cfg["miRBase"].update(organism=resources["species_code"], version="22.1")
    cfg["General"].update(cleanupFlag="1", parallel="1", nthreads="16", libraryJobs="4",
                          outputFolder=str(out / "run"))
    with (out / "miRador.ini").open("x") as handle:
        cfg.write(handle)


if __name__ == "__main__":
    configure(Path(sys.argv[1]))
