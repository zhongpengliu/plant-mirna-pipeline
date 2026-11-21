#!/usr/bin/env python3
"""安装与核验固定 UEA Workbench/PAREsnip2 分发；只由00安装步骤调用。"""
import argparse
import hashlib
import json
import os
from pathlib import Path
import shutil
import stat
import subprocess
import sys
import tempfile
import zipfile
import zlib

VERSION = "UEA_Workbench_4.7_update"
ARCHIVE_URL = "https://downloads.sourceforge.net/project/srnaworkbench/Version4/UEA_Workbench_4.7_update.zip"
# 2026-10-24 实际下载官方包229547189字节，全部786个ZIP成员CRC核验通过。
ARCHIVE_SHA256 = "f244584f0c27de5a1814e24c82a32c77119e3811c7408ae597113eacf21c49fd"


def sha256(path):
    with Path(path).open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def run(command, cwd=None):
    print("运行：" + " ".join(map(str, command)), flush=True)
    result = subprocess.run(command, cwd=cwd, text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    if result.returncode:
        print(result.stdout, file=sys.stderr)
        result.check_returncode()
    return result.stdout


def create_wrapper(bundle, prefix):
    """Java依据jar位置建立User缓存；将jar硬链接/复制到本工程工作目录。"""
    wrapper = prefix / "bin/paresnip2"
    wrapper.write_text(wrapper_text(bundle, prefix))
    wrapper.chmod(0o755)
    return wrapper


def wrapper_text(bundle, prefix):
    """入口内容只由共享分发目录与环境前缀决定；环境重建或搬动后可按同一规则重写并核对。"""
    bin_dir = prefix / "bin"
    return ("#!" + str(bin_dir / "python3") + "\n"
        "import os, shutil, sys, tempfile\nfrom pathlib import Path\n"
        "bundle=Path(" + repr(str(bundle)) + ")\n"
        "runtime=Path(os.environ.get('PARESNIP2_WORKDIR') or tempfile.mkdtemp(prefix='.paresnip2-', dir=Path.cwd())).resolve()\n"
        "runtime.mkdir(parents=True, exist_ok=True)\n"
        "local_jar=runtime/'ServerWorkbench.jar'\n"
        "if local_jar.exists():\n"
        "    raise SystemExit('PAREsnip2工作目录已有程序，拒绝复用缓存：'+str(runtime))\n"
        "try:\n    os.link(bundle/'ServerWorkbench.jar', local_jar)\n"
        "except OSError:\n    shutil.copy2(bundle/'ServerWorkbench.jar', local_jar)\n"
        "for name in ('data','ExeFiles'):\n    (runtime/name).symlink_to(bundle/name, target_is_directory=True)\n"
        "os.chdir(runtime)\n"
        "os.execv(" + repr(str(bin_dir / "java")) + ", ['java','-Djava.awt.headless=true','-jar',str(local_jar),'-tool','paresnip2',*sys.argv[1:]])\n")


def verify(shared, prefix):
    metadata = shared / "metadata/paresnip2.install.json"
    info = json.loads(metadata.read_text())
    if info["archive_sha256"] != ARCHIVE_SHA256:
        raise ValueError("PAREsnip2安装记录不属于固定官方包")
    for label in ("jar", "rules", "rnaplex", "patman"):
        if sha256(info[label + "_path"]) != info[label + "_sha256"]:
            raise ValueError(f"PAREsnip2 {label} 与安装记录不一致")
    wrapper = prefix / "bin/paresnip2"
    if not wrapper.is_file():
        raise ValueError("PAREsnip2环境入口缺失")
    # 入口含环境绝对路径：按当前环境前缀重算期望内容（安装记录中的 wrapper_sha256 只代表首次安装的环境）
    if wrapper.read_text() != wrapper_text(Path(info["jar_path"]).parent, prefix):
        raise ValueError("PAREsnip2环境入口与固定分发或当前环境不一致")
    if sha256(info["probe_report_path"]) != info["probe_report_sha256"]:
        raise ValueError("PAREsnip2真实能力检查记录与安装证明不一致")
    print("固定PAREsnip2程序、规则、原生工具及安装记录核验通过。")
    return info


def install(shared, prefix):
    if sys.platform != "linux":
        raise ValueError("本安装入口面向 Linux；本机不登记Linux安装成功")
    if ARCHIVE_SHA256.startswith("PENDING"):
        raise ValueError("固定分发包尚未完成核验，拒绝安装未知版本")
    metadata = shared / "metadata/paresnip2.install.json"
    if metadata.exists():
        # 已有共享安装：环境重建（如工作流目录搬动后的 setup.sh --rebuild）只需为当前环境重写入口
        bundle = Path(json.loads(metadata.read_text())["jar_path"]).parent
        wrapper = prefix / "bin/paresnip2"
        if not wrapper.is_file() or wrapper.read_text() != wrapper_text(bundle, prefix):
            create_wrapper(bundle, prefix)
            print(f"已为当前环境写入 PAREsnip2 入口：{wrapper}")
        verify(shared, prefix)
        return
    archives = shared / "archives/sources"
    archives.mkdir(parents=True, exist_ok=True)
    archive = archives / (VERSION + ".zip")
    if not archive.is_file():
        partial = archive.with_suffix(".zip.partial")
        subprocess.run(["curl", "-fL", "--retry", "3", "--connect-timeout", "20",
                        "--output", str(partial), ARCHIVE_URL], check=True)
        if sha256(partial) != ARCHIVE_SHA256:
            raise ValueError(f"官方分发包SHA256不符：{partial}")
        partial.replace(archive)
    if sha256(archive) != ARCHIVE_SHA256:
        raise ValueError(f"已下载包SHA256不符：{archive}")
    dest = shared / "sources/UEA_Workbench" / VERSION
    dest.parent.mkdir(parents=True, exist_ok=True)
    # 失败重试可复用已经完整解压的固定包；逐文件CRC确认，不能复用混杂旧源码。
    if dest.exists():
        with zipfile.ZipFile(archive) as bundle:
            for member in bundle.infolist():
                if member.is_dir() or not member.filename.startswith("release/"):
                    continue
                installed = dest / member.filename.removeprefix("release/")
                checksum = 0
                with installed.open("rb") as handle:
                    for block in iter(lambda: handle.read(1024 * 1024), b""):
                        checksum = zlib.crc32(block, checksum)
                if installed.stat().st_size != member.file_size or checksum != member.CRC:
                    raise ValueError(f"已解压固定包内容不一致：{installed}")
        print("复用CRC核验完整的固定分发包；继续安装能力探测。")
    with tempfile.TemporaryDirectory(prefix=".paresnip2-", dir=dest.parent) as temporary:
        stage = Path(temporary)
        with zipfile.ZipFile(archive) as bundle:
            bad = bundle.testzip()
            if bad:
                raise ValueError(f"ZIP CRC不符：{bad}")
            for member in bundle.infolist():
                parts = Path(member.filename).parts
                if member.filename.startswith("/") or ".." in parts:
                    raise ValueError("官方ZIP含不安全路径")
            bundle.extractall(stage)
        release = stage / "release"
        for entry in ("ServerWorkbench.jar", "ExeFiles/linux/RNAplex", "ExeFiles/linux/patman",
                      "data/default_params/paresnip2_allen.cfg"):
            if not (release / entry).is_file():
                raise ValueError(f"官方分发缺少：{entry}")
        if not dest.exists():
            shutil.move(str(release), str(dest))
    jar = dest / "ServerWorkbench.jar"
    rules = dest / "data/default_params/paresnip2_allen.cfg"
    native = dest / "ExeFiles/linux/RNAplex"
    patman = dest / "ExeFiles/linux/patman"
    native.chmod(native.stat().st_mode | stat.S_IXUSR | stat.S_IXGRP | stat.S_IXOTH)
    patman.chmod(patman.stat().st_mode | stat.S_IXUSR | stat.S_IXGRP | stat.S_IXOTH)
    native_version = run([str(native), "--version"]).strip()
    bin_dir = prefix / "bin"
    wrapper = create_wrapper(dest, prefix)
    # 能力探测必须调用真实引擎；仅接受参数不构成50nt支持证据。
    from paresnip2_probe import probe
    build = shared / "build"
    build.mkdir(parents=True, exist_ok=True)
    probe_dir = Path(tempfile.mkdtemp(prefix="paresnip2-probe-", dir=build))
    capability = probe(wrapper, rules, probe_dir)
    # probe也包含rules_sha256；先复制能力字段，再用本次文件指纹覆盖同名字段。
    # 不能将两份同名关键字同时传入dict(..., **capability)，否则安装最后一步会报TypeError。
    info = dict(capability, version=VERSION, archive_url=ARCHIVE_URL, archive_sha256=ARCHIVE_SHA256,
                archive_path=str(archive), jar_path=str(jar), jar_sha256=sha256(jar),
                rules_path=str(rules), rules_sha256=sha256(rules),
                rnaplex_path=str(native), rnaplex_sha256=sha256(native),
                patman_path=str(patman), patman_sha256=sha256(patman),
                rnaplex_version=native_version, java_version=run([str(bin_dir / "java"), "-version"]).strip(),
                wrapper_path=str(wrapper), wrapper_sha256=sha256(wrapper),
                probe_report_path=str(probe_dir / "probe.json"),
                probe_report_sha256=sha256(probe_dir / "probe.json"))
    metadata.parent.mkdir(parents=True, exist_ok=True)
    metadata.write_text(json.dumps(info, ensure_ascii=False, indent=2) + "\n")
    verify(shared, prefix)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("install", "verify"))
    parser.add_argument("--shared", type=Path, required=True)
    parser.add_argument("--prefix", type=Path, default=os.environ.get("CONDA_PREFIX"))
    args = parser.parse_args()
    if not args.prefix or not args.prefix.is_absolute() or not args.shared.is_absolute():
        parser.error("必须在mirna-degradome环境内运行，并使用绝对共享路径")
    try:
        (install if args.action == "install" else verify)(args.shared, args.prefix)
    except (OSError, ValueError, KeyError, subprocess.CalledProcessError) as error:
        parser.exit(1, f"PAREsnip2安装停止：{error}\n")


if __name__ == "__main__":
    main()
