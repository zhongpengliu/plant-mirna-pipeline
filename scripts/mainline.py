#!/usr/bin/env python3
"""主流程入口：契约检查、路径解析、按契约拒绝未授权模块。

本脚本不是“假装 01–12 可一键全跑”的总控。已验收 01–09 数据只读复用。
未授权启动的模块以 config/mainline.json 的 do_not_start 为准，而不是把 11/12 写死在代码里。
不得调用或复制 v2.2.0 官方 08/09/10，或把作业 77723 当作本树 10 的结果。
"""
from __future__ import annotations

import hashlib
import json
import os
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
CONTRACT_PATH = ROOT / "config" / "mainline.json"


def load_contract() -> dict:
    return json.loads(CONTRACT_PATH.read_text(encoding="utf-8"))


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def resolve(root: Path, rel: str) -> Path:
    p = Path(rel)
    return p if p.is_absolute() else (root / rel)


def data_root(contract: dict, spec: dict) -> Path:
    kind = spec.get("data_root")
    if kind == "upstream":
        return Path(contract["upstream_accepted_root"])
    if kind == "accepted_10_tree":
        return Path(contract["accepted_10_tree"])
    if kind == "published":
        return Path(spec.get("source_tree") or contract["formal_published_current"])
    return ROOT


def forbidden_start(contract: dict) -> set[str]:
    return set(contract.get("do_not_start") or [])


def module_code(name: str) -> Path:
    return ROOT / "modules" / name


def check_not_symlink_into_old(path: Path, *old_roots: Path) -> list[str]:
    errors = []
    if path.is_symlink():
        target = path.resolve()
        for old in old_roots:
            try:
                target.relative_to(old.resolve())
            except ValueError:
                continue
            errors.append(f"{path} 是指向旧树的符号链接 -> {target}")
    return errors


def check_contracts() -> int:
    c = load_contract()
    errors: list[str] = []
    warnings: list[str] = []
    upstream = Path(c["upstream_accepted_root"])
    published = Path(c["formal_published_current"])
    old_official = [
        upstream / "modules" / "08_differential_expression",
        upstream / "modules" / "09_target_prediction",
        upstream / "modules" / "10_degradome",
    ]

    if not CONTRACT_PATH.is_file():
        errors.append(f"缺少契约 {CONTRACT_PATH}")
    status = c.get("status")
    if status not in {"release_candidate", "published"}:
        errors.append("本树状态必须是 release_candidate 或 published，收到：%s" % status)
    if status == "published":
        if c.get("version") != Path(c.get("tree") or ROOT).name and c.get("version") != ROOT.name:
            errors.append("正式发布的 version 必须与目录名一致")
        if ROOT.name != c.get("version"):
            errors.append("正式发布目录名 %s 与契约 version=%s 不一致" % (ROOT.name, c.get("version")))
    if not published.is_dir():
        warnings.append(f"已发布 current 目标不存在：{published}")

    # New tree entries must exist as real directories, not old official modules.
    for name in (
        "08_differential_expression",
        "09_target_prediction",
        "10_degradome",
    ):
        code = module_code(name)
        if not code.is_dir():
            errors.append(f"新版本缺少标准模块目录：{code}")
            continue
        errors.extend(check_not_symlink_into_old(code, *old_official, upstream / "modules"))
        entry = code / "run.slurm"
        if not entry.is_file():
            errors.append(f"缺少新版本运行入口：{entry}")
        elif entry.is_symlink():
            errors.extend(check_not_symlink_into_old(entry, *old_official))

    # 08 unique-line markers
    eight = module_code("08_differential_expression")
    if not (eight / "lib" / "01_prepare.py").is_file():
        errors.append("08 缺少标准主集准备程序 01_prepare.py")
    if not (eight / "config" / "main_set.env").is_file():
        errors.append("08 缺少主集合配置 config/main_set.env")
    run8 = (eight / "run.slurm").read_text(encoding="utf-8") if (eight / "run.slurm").is_file() else ""
    if "01_from_02" in run8 and "作为默认入口" in run8:
        errors.append("08 run.slurm 仍把官方 from_02 当作默认入口")
    if "A_from03_pure_tier12" not in run8 and "MAIN_SET" not in run8:
        errors.append("08 运行入口未绑定主集合 A / 可配置 MAIN_SET")

    # 09 unique-line + contract, not official empty 09
    nine = module_code("09_target_prediction")
    if not (nine / "04_filter_differential" / "link_targets.py").is_file() and not list(
        nine.glob("04_*/link_targets.py")
    ):
        # official 09 used different layout; unique line has 04_filter_differential
        if not (nine / "04_filter_differential").is_dir():
            errors.append("09 未整合唯一主线 04_filter_differential")
    run9 = (nine / "run.slurm").read_text(encoding="utf-8") if (nine / "run.slurm").is_file() else ""
    if "module_identity.py" not in run9:
        errors.append("09 run.slurm 未使用版本感知入口 module_identity.py")
    if "v2.2.0/modules/09_target_prediction" in run9 and ("停止" not in run9 and "拒绝" not in run9):
        errors.append("09 运行入口可能写入 v2.2.0 官方 09")
    if "modules/_09_tier12_20261119" in run9:
        errors.append("09 运行入口仍把日期目录当作自身模块路径")
    prepare9 = nine / "01_prepare_inputs" / "run.sh"
    if prepare9.is_file():
        p9 = prepare9.read_text(encoding="utf-8")
        if "current_inputs.py" not in p9:
            errors.append("09/01 未使用可配置上游契约")
        if "$project_dir/modules/07_quantification/results/final" in p9 or "$project_dir/modules/06_validation/results/final" in p9:
            errors.append("09/01 仍硬编码当前树下不存在的 06/07 结果路径")

    # 10 must contain the repaired logic, not official 10 copy
    ten = module_code("10_degradome")
    rp = ten / "03_paresnip2" / "run_paresnip2.py"
    if not rp.is_file():
        errors.append("10 缺少 03_paresnip2/run_paresnip2.py")
    else:
        txt = rp.read_text(encoding="utf-8")
        for needle in (
            "effective_compute_resources",
            "capture_execution_identity",
            "finalize_if_stable",
        ):
            if needle not in txt:
                errors.append(f"10 未整合已修复逻辑：缺少 {needle}")
        if "install[\"wrapper_sha256\"]" in txt and "which(" in txt:
            # crude: assignment of first-install hash to which() was the 77714 bug
            if "wrapper_sha256" in txt and "shutil.which" in txt and "install.get" in txt:
                pass
    if not (ten / "lib" / "tool_identity.py").is_file():
        errors.append("10 缺少 lib/tool_identity.py")
    if not (ROOT / "scripts" / "run_config.py").is_file():
        errors.append("缺少统一资源契约 scripts/run_config.py")
    if not (ROOT / "scripts" / "manifest_identity.py").is_file():
        errors.append("缺少跨工程根清单核验 scripts/manifest_identity.py")
    if not (ROOT / "scripts" / "module_identity.py").is_file():
        errors.append("缺少版本感知模块入口 scripts/module_identity.py")
    run10 = (ten / "run.slurm").read_text(encoding="utf-8") if (ten / "run.slurm").is_file() else ""
    if "MIRNA_RUN_CONTRACT" not in run10:
        errors.append("10 run.slurm 未启用 MIRNA_RUN_CONTRACT")
    if "module_identity.py" not in run10:
        errors.append("10 run.slurm 未使用版本感知入口 module_identity.py")
    link = ten / "05_link_results" / "link_results.py"
    if link.is_file() and "verify_source_manifest" not in link.read_text(encoding="utf-8"):
        errors.append("10/05 未使用统一清单核验 manifest_identity")
    if "12" in run10 and "#SBATCH --cpus-per-task=12" in run10 and "拒绝" not in run10:
        errors.append("10 入口仍是官方 12 核提交脚本")

    # Accepted 08/09 data reuse (read-only contract)
    spec8 = c["modules"]["08_differential_expression"]
    path8 = resolve(data_root(c, spec8), spec8["data"])
    if not (path8 / "differential" / "summary.tsv").is_file():
        errors.append(f"已验收 08 主集合结果不可读：{path8}")
    complete8 = resolve(data_root(c, spec8), spec8.get("complete", ""))
    if spec8.get("complete") and not complete8.is_file():
        errors.append(f"缺少 08 完成标记：{complete8}")

    spec9 = c["modules"]["09_target_prediction"]
    mature = resolve(data_root(c, spec9), spec9["prepare"]) / "sequences" / "mature.fa"
    if not mature.is_file():
        errors.append(f"已验收 09 mature.fa 不可读：{mature}")
    else:
        got = sha256_file(mature)
        expect = spec9.get("mature_sha256")
        if expect and got != expect:
            errors.append(f"09 mature.fa 哈希不兼容：got={got} expect={expect}")

    # 10：本树已验收，或只读复用正式发布树中的已验收结果；不得把 77723 当作本树结果。
    spec10 = c["modules"]["10_degradome"]
    root10 = data_root(c, spec10)
    local10_results = ten / "03_paresnip2" / "results"
    done10 = resolve(root10, spec10.get("complete") or "state/pipeline/10_degradome.complete.done")
    data10 = spec10.get("data")
    five = resolve(root10, data10) / "complete.done" if data10 else root10 / "modules/10_degradome/05_link_results/results/complete.done"
    if spec10.get("data_root") == "this_tree" or (status == "published" and root10.resolve() == ROOT.resolve()):
        if not done10.is_file():
            errors.append("正式发布缺少本树 10 完成标记：%s" % done10)
        if not five.is_file():
            errors.append("正式发布缺少本树 10/05 完成标记：%s" % five)
    elif spec10.get("data_root") in {"published", "accepted_10_tree"}:
        if not done10.is_file():
            errors.append("只读复用的正式版 10 完成标记不可读：%s" % done10)
        if not five.is_file():
            errors.append("只读复用的正式版 10/05 完成标记不可读：%s" % five)
        if (ROOT / "state" / "pipeline" / "10_degradome.complete.done").is_file() or (
            local10_results.is_dir() and any(local10_results.iterdir())
        ):
            warnings.append("本候选树出现 10 结果或完成标记；须确认不是改写已验收 10，也不是 77723 复制")
    else:
        if (ten / "state").is_dir() or (ROOT / "state" / "pipeline" / "10_degradome.complete.done").is_file():
            warnings.append("本树已出现 10 状态文件，须确认不是从 77723 复制而来")
        if local10_results.is_dir() and any(local10_results.iterdir()):
            warnings.append("本树 10/03 已有结果目录；须确认不是 77723 现场复制")

    # Resource / pixi pointers
    pixi = Path(c.get("pixi_manifest") or "")
    if pixi and not pixi.is_file():
        warnings.append(f"PIXIE 清单不存在：{pixi}（本树可在验证 10 前补齐）")

    print(f"版本：{c['version']}  状态：{c['status']}")
    print(f"本树：{c['tree']}")
    print(f"已验收数据根：{upstream}")
    print(f"正式已发布 current：{published}")
    print("标准模块入口：")
    listed = [name for name in c["modules"] if name not in forbidden_start(c)]
    for name in listed:
        print(f"  {name}: {module_code(name) / 'run.slurm'}")
    if warnings:
        print("注意：")
        for w in warnings:
            print(f"  - {w}")
    if errors:
        print("契约检查失败：")
        for e in errors:
            print(f"  - {e}")
        return 1
    print("契约检查通过。")
    note = (c.get("status_note") or "").strip()
    if note:
        print(note)
    elif status == "published":
        print("10 已在本树验收；08/09 为契约核验后的只读复用。")
    else:
        print("本树尚未正式发布，不得把本树称作已发布最新版，也不得提前切换 current。")
    return 0


def cmd_path(name: str) -> int:
    c = load_contract()
    if name in forbidden_start(c):
        print(f"拒绝：未授权启动 {name}", file=sys.stderr)
        return 3
    if name not in c["modules"]:
        print(f"未知模块：{name}", file=sys.stderr)
        return 2
    print(module_code(name))
    return 0


def cmd_data(name: str) -> int:
    c = load_contract()
    spec = c["modules"][name]
    if not spec.get("data"):
        print(f"{name} 在本树尚无已验收数据（10 必须用本树代码独立跑验证）")
        return 0
    print(resolve(data_root(c, spec), spec["data"]))
    return 0


def main(argv: list[str]) -> int:
    if not argv or argv[0] in {"-h", "--help", "help"}:
        print(
            "用法：python3 scripts/mainline.py check|path <module>|data <module>\n"
            "check  核验本树为新主流程、契约与已验收哈希\n"
            "path   打印本树标准模块代码目录\n"
            "data   打印只读复用的已验收数据路径"
        )
        return 0
    cmd = argv[0]
    if cmd == "check":
        return check_contracts()
    if cmd == "path" and len(argv) == 2:
        return cmd_path(argv[1])
    if cmd == "data" and len(argv) == 2:
        return cmd_data(argv[1])
    print("未知命令", file=sys.stderr)
    return 2


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
