#!/usr/bin/env python3
"""标准模块入口的版本感知身份核验。

入口脚本用自己所在目录定位模块，再读取本树 config/mainline.json 的声明版本。
正式版目录名与契约 version 一致即可运行；禁止把路径白名单写死为某一个候选版字符串，
也不能只靠复制/改名而不更新契约。
"""
from __future__ import annotations

import argparse
import json
import shlex
import sys
from pathlib import Path


class ModuleIdentityError(ValueError):
    """模块入口身份不满足。"""


def load_mainline(root):
    path = Path(root) / "config" / "mainline.json"
    if not path.is_file():
        raise ModuleIdentityError("缺少本树契约：%s" % path)
    return json.loads(path.read_text()), path


def discover_module_dir(script_dir, submit_dir=None):
    """优先使用 Slurm 提交目录（其中须有 run.slurm），否则使用入口脚本所在目录。"""
    if submit_dir:
        submit = Path(submit_dir)
        if (submit / "run.slurm").is_file():
            return submit
    return Path(script_dir)


def validate_module_entry(module_name, module_dir, expected_names=None):
    module_dir = Path(module_dir)
    if not module_dir.is_dir():
        raise ModuleIdentityError("模块目录不存在：%s" % module_dir)
    if module_dir.is_symlink():
        raise ModuleIdentityError("标准模块目录不能是符号链接：%s -> %s" % (module_dir, module_dir.resolve()))
    if not (module_dir / "run.slurm").is_file():
        raise ModuleIdentityError("缺少模块入口：%s/run.slurm" % module_dir)
    if (module_dir / "run.slurm").is_symlink():
        raise ModuleIdentityError("模块入口不能是符号链接：%s/run.slurm" % module_dir)
    allowed = list(expected_names or (module_name,))
    if module_dir.name not in allowed:
        raise ModuleIdentityError("目录名不是标准模块 %s：%s" % (module_name, module_dir))
    root = module_dir.parent.parent
    if module_dir.parent.name != "modules":
        raise ModuleIdentityError("模块必须位于 <工程根>/modules/<标准名>：%s" % module_dir)
    if not (root / "scripts" / "project.sh").is_file():
        raise ModuleIdentityError("无法从模块目录定位工程根：%s" % module_dir)
    try:
        resolved_module = module_dir.resolve()
        expected = (root / "modules" / module_dir.name).resolve()
    except OSError as exc:
        raise ModuleIdentityError("无法解析模块路径：%s" % exc)
    if resolved_module != expected:
        raise ModuleIdentityError("模块路径与本树标准位置不一致：%s 对 %s" % (resolved_module, expected))
    contract, contract_path = load_mainline(root)
    version = str(contract.get("version") or "").strip()
    if not version:
        raise ModuleIdentityError("config/mainline.json 缺少 version")
    if root.name != version:
        raise ModuleIdentityError(
            "目录名 %s 与契约 version=%s 不一致；发布时须同步更新 config/mainline.json，不能只改名"
            % (root.name, version)
        )
    declared_tree = contract.get("tree")
    if declared_tree:
        try:
            if Path(declared_tree).resolve() != root.resolve():
                raise ModuleIdentityError(
                    "契约 tree 与实际工程根不一致：%s 对 %s" % (declared_tree, root)
                )
        except OSError as exc:
            raise ModuleIdentityError("无法解析契约 tree：%s" % exc)
    return {
        "module_dir": str(resolved_module),
        "root": str(root.resolve()),
        "module": module_dir.name,
        "version": version,
        "status": str(contract.get("status") or ""),
        "contract": str(contract_path.resolve()),
    }


def emit_bash(identity):
    lines = [
        "ROOT=%s" % shlex.quote(identity["root"]),
        "MODULE_DIR=%s" % shlex.quote(identity["module_dir"]),
        "TREE_VERSION=%s" % shlex.quote(identity["version"]),
        "TREE_STATUS=%s" % shlex.quote(identity["status"]),
        "export ROOT MODULE_DIR TREE_VERSION TREE_STATUS",
    ]
    return "\n".join(lines) + "\n"


def main(argv):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("command", choices=("export", "check"))
    parser.add_argument("--module", required=True, help="标准模块名，如 10_degradome")
    parser.add_argument("--module-dir", required=True)
    parser.add_argument("--submit-dir")
    args = parser.parse_args(argv)
    module_dir = discover_module_dir(args.module_dir, args.submit_dir)
    try:
        identity = validate_module_entry(args.module, module_dir)
    except ModuleIdentityError as error:
        sys.stderr.write("模块入口身份核验失败：%s\n" % error)
        return 2
    if args.command == "export":
        sys.stdout.write(emit_bash(identity))
    else:
        sys.stdout.write(
            "模块入口通过：version=%s status=%s dir=%s\n"
            % (identity["version"], identity["status"], identity["module_dir"])
        )
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
