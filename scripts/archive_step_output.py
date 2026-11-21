#!/usr/bin/env python3
"""按统一机制归档某一步的非空输出，移动而不删除，供失败后续跑。

不会覆盖已有归档；写入 README 与文件哈希。默认只归档步骤的 results/ 目录。
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import shutil
import sys
from datetime import datetime
from pathlib import Path


class ArchiveError(ValueError):
    """归档失败。"""


def _sha256(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def _now():
    env_tz = os.environ.get("TZ")
    # 记录本地时间；集群与本机均按 Asia/Shanghai 约定。
    return datetime.now().strftime("%Y-%m-%d %H:%M:%S %z").strip() or datetime.now().strftime("%Y-%m-%d %H:%M:%S")


def _list_files(root):
    files = []
    for dirpath, dirnames, filenames in os.walk(root):
        dirnames.sort()
        for name in sorted(filenames):
            path = Path(dirpath) / name
            if path.is_file() and not path.is_symlink():
                files.append(path)
    return files


def archive_step_output(module_dir, step, reason, job_id=None, source="results"):
    module_dir = Path(module_dir).resolve()
    step_dir = module_dir / step
    source_dir = step_dir / source
    if not source_dir.exists():
        raise ArchiveError("没有可归档的输出：%s" % source_dir)
    if source_dir.is_symlink():
        raise ArchiveError("拒绝归档符号链接输出：%s" % source_dir)
    if not source_dir.is_dir():
        raise ArchiveError("输出不是目录：%s" % source_dir)
    entries = list(source_dir.iterdir())
    if not entries:
        raise ArchiveError("输出目录为空，无需归档：%s" % source_dir)
    tag = "attempt-%s" % (job_id if job_id else datetime.now().strftime("%Y%m%d%H%M%S"))
    archive_root = module_dir / "archive" / tag
    destination = archive_root / ("%s_%s" % (step, source))
    if destination.exists() or archive_root.exists() and destination.parent.exists() and destination.exists():
        raise ArchiveError("归档目标已存在，拒绝覆盖：%s" % destination)
    archive_root.mkdir(parents=True, exist_ok=True)
    if destination.exists():
        raise ArchiveError("归档目标已存在，拒绝覆盖：%s" % destination)
    hashes = {}
    for path in _list_files(source_dir):
        hashes[str(path.relative_to(source_dir))] = {
            "sha256": _sha256(path),
            "size": path.stat().st_size,
        }
    shutil.move(str(source_dir), str(destination))
    if source_dir.exists():
        raise ArchiveError("移动后源目录仍存在：%s" % source_dir)
    readme = archive_root / "README.md"
    manifest = archive_root / "archived_files.sha256.json"
    record = {
        "archived_at": _now(),
        "module_dir": str(module_dir),
        "step": step,
        "source": source,
        "original": str(source_dir),
        "destination": str(destination),
        "job_id": job_id,
        "reason": reason,
        "file_count": len(hashes),
        "files": hashes,
        "note": "移动归档，未删除。此目录不是正式完成结果，不得当作验收通过。",
    }
    manifest.write_text(json.dumps(record, ensure_ascii=False, indent=2) + "\n")
    readme.write_text(
        "# 步骤输出归档 %s\n\n"
        "- 时间：%s\n"
        "- 模块：%s\n"
        "- 步骤：%s/%s\n"
        "- 原路径：%s\n"
        "- 归档位置：%s\n"
        "- 作业：%s\n"
        "- 原因：%s\n"
        "- 文件数：%s\n\n"
        "本归档只保留失败或中断时的非空输出，不能代替正式完成标记。\n"
        % (
            tag,
            record["archived_at"],
            module_dir,
            step,
            source,
            source_dir,
            destination,
            job_id or "未提供",
            reason,
            len(hashes),
        )
    )
    return record


def main(argv):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--module-dir", required=True, type=Path)
    parser.add_argument("--step", required=True)
    parser.add_argument("--reason", required=True)
    parser.add_argument("--job-id")
    parser.add_argument("--source", default="results")
    args = parser.parse_args(argv)
    try:
        record = archive_step_output(args.module_dir, args.step, args.reason, job_id=args.job_id, source=args.source)
    except (OSError, ArchiveError) as error:
        sys.stderr.write("归档失败：%s\n" % error)
        return 1
    sys.stdout.write("已归档到 %s（%s 个文件）\n" % (record["destination"], record["file_count"]))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
