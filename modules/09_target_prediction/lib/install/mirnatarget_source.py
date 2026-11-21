#!/usr/bin/env python3
"""Install/verify pinned MiRNATarget source without importing or running prediction.

Only the two executable scripts are extracted from the verified official archive.
The archive retains the complete upstream tree. The original scripts are immutable
inputs; the small, checked unified patch produces a separate runtime directory.
"""
import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import shlex
import sys
import tarfile

COMMIT = "ea5d66e5c547bda2d171af0a9451b7d72a78ac44"
SCORING_REVISION = "alignment-columns-v1"
URL = f"https://codeload.github.com/jtremblay/MiRNATarget/tar.gz/{COMMIT}"
ARCHIVE_SHA256 = "7afafca67e5a4f6d8ef0f67cf898f9e4b494b9bd2f1df11dab175d6808126866"
ORIGINAL_SHA256 = {
    "parse_ssearch.py": "2ff0f60ebce22cc605c0fdaf1a432efb8d337d1d5c5a09e8d14f53a6a4212932",
    "parse_mirna_targets.py": "9a5cb388cb4e02e68b436963b159573a0aa9155d50dc86de1b41fd59c74a4806",
}
COMMANDS = {"mirnatarget-parse-ssearch": "parse_ssearch.py",
            "mirnatarget-score": "parse_mirna_targets.py"}


def digest(data):
    return hashlib.sha256(data).hexdigest()


def apply_patch(originals, patch):
    """Apply exact unified-diff hunks using only the selected environment's stdlib."""
    output = {name: data.decode().splitlines(keepends=True)
              for name, data in originals.items()}
    offsets = {name: 0 for name in originals}
    lines = patch.decode().splitlines(keepends=True)
    current = None
    index = 0
    while index < len(lines):
        line = lines[index]
        if line.startswith("--- a/"):
            current = line.removeprefix("--- a/").strip()
            if current not in originals or lines[index + 1] != "+++ b/" + current + "\n":
                raise ValueError("补丁文件名与固定源码不符")
            index += 2
            continue
        match = re.fullmatch(r"@@ -(\d+),(\d+) \+(\d+),(\d+) @@\n", line)
        if not match or current is None:
            raise ValueError("不支持的补丁格式")
        index += 1
        old, new = [], []
        while index < len(lines) and not lines[index].startswith(("@@ ", "--- a/")):
            kind, value = lines[index][0], lines[index][1:]
            if kind in " -":
                old.append(value)
            if kind in " +":
                new.append(value)
            if kind not in " +-":
                raise ValueError("无效的补丁行")
            index += 1
        start = int(match[1]) - 1 + offsets[current]
        if (len(old) != int(match[2]) or len(new) != int(match[4])
                or start != int(match[3]) - 1 or output[current][start:start + len(old)] != old):
            raise ValueError("固定源码与补丁上下文不一致")
        output[current][start:start + len(old)] = new
        offsets[current] += len(new) - len(old)
    return {name: "".join(lines).encode() for name, lines in output.items()}


def expected_state(shared, prefix, patch, originals):
    source = shared / "sources/MiRNATarget"
    runtime = apply_patch(originals, patch)
    files = {source / "original" / name: data for name, data in originals.items()}
    files.update({source / "runtime" / name: data for name, data in runtime.items()})
    files[source / "patches/runtime.patch"] = patch
    for command, script in COMMANDS.items():
        # An explicit environment interpreter keeps wrappers independent of the
        # calling shell, activated environment, and the installing project path.
        wrapper = ("#!/usr/bin/env bash\nset -euo pipefail\nexec "
                   + shlex.quote(str(prefix / "bin/python")) + " "
                   + shlex.quote(str(source / "runtime" / script)) + ' "$@"\n')
        files[prefix / "bin" / command] = wrapper.encode()
    manifest = {
        "tool": "MiRNATarget", "commit": COMMIT, "commit_date": "2023-02-13",
        "scoring_revision": SCORING_REVISION,
        "archive_url": URL, "archive_sha256": ARCHIVE_SHA256,
        "upstream_license": "No license file in pinned upstream archive; source downloaded at installation",
        "patch_sha256": digest(patch), "environment_prefix": str(prefix),
        "files": {str(path): digest(data) for path, data in files.items()},
    }
    metadata = shared / "metadata"
    files[metadata / "MiRNATarget.installation.json"] = (
        json.dumps(manifest, indent=2, sort_keys=True) + "\n").encode()
    files[metadata / "MiRNATarget.source.sha256"] = "".join(
        f"{digest(data)}  {path.relative_to(shared)}\n"
        for path, data in files.items() if path.is_relative_to(shared)
    ).encode()
    files[metadata / "MiRNATarget.origin.tsv"] = (
        "tool\turl\tcommit\tcommit_date\tarchive_sha256\tpatch_sha256\tscoring_revision\n"
        f"MiRNATarget\t{URL}\t{COMMIT}\t2023-02-13\t{ARCHIVE_SHA256}\t{digest(patch)}\t{SCORING_REVISION}\n"
    ).encode()
    return files


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("install", "verify"))
    parser.add_argument("--shared", type=Path, required=True)
    parser.add_argument("--prefix", type=Path, required=True)
    parser.add_argument("--patch", type=Path, required=True)
    args = parser.parse_args()
    # Canonical paths keep shared records consistent across /var versus /private/var
    # and user-selected symlink aliases, without changing the environment location.
    args.shared = args.shared.resolve()
    args.prefix = args.prefix.resolve()
    if args.prefix.name != "mirna-mirnatarget":
        raise ValueError("只能使用专用 mirna-mirnatarget 环境")
    archive = args.shared / f"archives/targets/MiRNATarget-{COMMIT}.tar.gz"
    if digest(archive.read_bytes()) != ARCHIVE_SHA256:
        raise ValueError("固定源码压缩包 SHA256 不匹配")
    originals = {}
    with tarfile.open(archive, "r:gz") as handle:
        for name, expected in ORIGINAL_SHA256.items():
            member = handle.getmember(f"MiRNATarget-{COMMIT}/{name}")
            if not member.isfile():
                raise ValueError("源码入口不是普通文件")
            data = handle.extractfile(member).read()
            if digest(data) != expected:
                raise ValueError("原始脚本 SHA256 不匹配：" + name)
            originals[name] = data
    files = expected_state(args.shared, args.prefix, args.patch.read_bytes(), originals)
    if args.action == "install":
        # The complete archive and originals are checked before any entry is replaced.
        for path, data in files.items():
            path.parent.mkdir(parents=True, exist_ok=True)
            temporary = path.with_name(path.name + ".partial")
            temporary.write_bytes(data)
            if path.name in COMMANDS:
                temporary.chmod(0o755)
            os.replace(temporary, path)
    for path, data in files.items():
        if path.read_bytes() != data:
            raise ValueError("安装文件哈希不匹配：" + str(path))
        if path.name in COMMANDS and not os.access(path, os.X_OK):
            raise ValueError("入口不可执行：" + str(path))
    print("MiRNATarget 固定源码、补丁、运行脚本和环境入口核验通过。")


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError, KeyError, tarfile.TarError) as error:
        print("MiRNATarget 核验未通过：" + str(error), file=sys.stderr)
        sys.exit(1)
