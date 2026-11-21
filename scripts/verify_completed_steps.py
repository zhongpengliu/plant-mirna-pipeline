#!/usr/bin/env python3
"""续跑前核验已完成步骤的完成标记、来源清单与可选工具身份未变。"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

from manifest_identity import ManifestIdentityError, sha256_file, verify_source_manifest


class CompletedStepError(ValueError):
    """已完成步骤核验失败。"""


def load_lock(path):
    return json.loads(Path(path).read_text())


def verify_steps(module_dir, steps, lock=None, configured_roots=None):
    module_dir = Path(module_dir).resolve()
    lock = lock or {}
    expected = lock.get("steps") or {}
    reports = []
    for step in steps:
        folder = module_dir / step / "results"
        done = folder / "complete.done"
        if not done.is_file():
            raise CompletedStepError("缺少完成标记：%s" % done)
        manifest = folder / "sources.json"
        if not manifest.is_file():
            raise CompletedStepError("缺少来源清单：%s" % manifest)
        payload = json.loads(manifest.read_text())
        if payload.get("source_sha256"):
            verify_source_manifest(folder, {}, configured_roots=configured_roots or (module_dir.parents[1],))
        info = {
            "step": step,
            "complete_done": str(done),
            "complete_sha256": sha256_file(done),
            "complete_text": done.read_text().strip(),
            "sources_json": str(folder / "sources.json"),
            "sources_sha256": sha256_file(folder / "sources.json"),
        }
        wanted = expected.get(step)
        if wanted:
            if wanted.get("complete_sha256") and wanted["complete_sha256"] != info["complete_sha256"]:
                raise CompletedStepError("%s 完成标记哈希已变化" % step)
            if wanted.get("complete_text") and wanted["complete_text"] != info["complete_text"]:
                raise CompletedStepError("%s 完成标记内容已变化：%s" % (step, info["complete_text"]))
            if wanted.get("sources_sha256") and wanted["sources_sha256"] != info["sources_sha256"]:
                raise CompletedStepError("%s 来源清单哈希已变化" % step)
        reports.append(info)
    identity_paths = lock.get("identity_files") or {}
    for label, spec in identity_paths.items():
        path = Path(spec["path"])
        if not path.is_file():
            raise CompletedStepError("身份文件不存在：%s（%s）" % (path, label))
        actual = sha256_file(path)
        if spec.get("sha256") and actual != spec["sha256"]:
            raise CompletedStepError("工具或输入身份已变化：%s" % label)
    return reports


def main(argv):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--module-dir", required=True, type=Path)
    parser.add_argument("--steps", required=True, help="逗号分隔的步骤目录名")
    parser.add_argument("--lock", type=Path, help="续跑前记录的身份锁文件")
    args = parser.parse_args(argv)
    steps = [item.strip() for item in args.steps.split(",") if item.strip()]
    lock = load_lock(args.lock) if args.lock else {}
    try:
        reports = verify_steps(args.module_dir, steps, lock=lock)
    except (OSError, CompletedStepError, ManifestIdentityError, KeyError, TypeError) as error:
        sys.stderr.write("已完成步骤核验失败：%s\n" % error)
        return 1
    sys.stdout.write(json.dumps({"ok": True, "steps": reports}, ensure_ascii=False, indent=2) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
