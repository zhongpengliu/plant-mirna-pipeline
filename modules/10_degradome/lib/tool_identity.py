#!/usr/bin/env python3
"""运行期工具与输入身份：区分核心安装物与当前环境入口。

核心身份（jar、Allen 规则、RNAplex、patman 以及分析输入）必须与安装记录或开跑快照一致。
环境入口（当前 PATH 解析到的 paresnip2 wrapper）含环境绝对路径，其内容可以不同于
首次安装记录中的 wrapper_sha256；安装有效性仍按官方 verify() 规则检查当前前缀。

开跑时捕获“实际解析到的路径+哈希”，结束后对同一组对象复算。任一核心工具、
规则、输入或当前入口在运行中被替换，必须失败，不得静默接受，也不得因此写完成标记。
不向公共安装目录写入新记录。
"""
import hashlib
import json
import os
from collections import OrderedDict
from datetime import datetime
from pathlib import Path


class IdentityError(ValueError):
    """身份核验失败。"""


def sha256(path):
    digest = hashlib.sha256()
    with open(str(path), "rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def file_identity(path, role):
    path = Path(path)
    if not path.is_file():
        raise IdentityError("缺少%s：%s" % (role, path))
    resolved = path.resolve()
    stat = resolved.stat()
    return OrderedDict([
        ("role", role),
        ("path", str(path)),
        ("resolved", str(resolved)),
        ("sha256", sha256(resolved)),
        ("size", stat.st_size),
    ])


def _check_core_against_install(ident, install, key):
    expected = install.get(key + "_sha256")
    if expected and ident["sha256"] != expected:
        raise IdentityError(
            "核心%s与安装记录不一致：%s 记录=%s 实际=%s"
            % (key, ident["resolved"], expected, ident["sha256"])
        )
    recorded_path = install.get(key + "_path")
    if recorded_path and Path(recorded_path).resolve() != Path(ident["resolved"]).resolve():
        raise IdentityError(
            "核心%s路径与安装记录不一致：记录=%s 实际=%s"
            % (key, recorded_path, ident["resolved"])
        )


def capture_execution_identity(install, wrapper_path, input_paths, install_json=None, now=None):
    """捕获本次运行实际使用的核心工具、当前入口和输入身份。

    install: paresnip2.install.json 的字典（只读）。
    wrapper_path: shutil.which("paresnip2") 解析出的当前入口。
    input_paths: {角色: 路径}，例如 mature/transcripts/degradome/02_sources。
    """
    core = OrderedDict()
    for role in ("jar", "rules", "rnaplex", "patman"):
        path = install[role + "_path"]
        ident = file_identity(path, role)
        _check_core_against_install(ident, install, role)
        core[role] = ident
    if "probe_report_path" in install:
        core["probe_report"] = file_identity(install["probe_report_path"], "probe_report")
        expected = install.get("probe_report_sha256")
        if expected and core["probe_report"]["sha256"] != expected:
            raise IdentityError("probe 报告与安装证明不一致")

    wrapper = file_identity(wrapper_path, "wrapper")
    first_path = install.get("wrapper_path")
    first_hash = install.get("wrapper_sha256")
    entry = OrderedDict([
        ("wrapper", wrapper),
        ("first_install_wrapper_path", first_path),
        ("first_install_wrapper_sha256", first_hash),
        ("matches_first_install_wrapper", bool(
            first_hash and wrapper["sha256"] == first_hash
            and first_path and Path(first_path).resolve() == Path(wrapper["resolved"]).resolve()
        )),
    ])
    # 当前入口可以不同于首次安装入口，但不能没有、也不能在运行中被替换。
    inputs = OrderedDict()
    for role, path in input_paths.items():
        inputs[role] = file_identity(path, role)

    record = None
    if install_json:
        record = file_identity(install_json, "install_json")

    return OrderedDict([
        ("captured_at", (now or datetime.now().strftime("%Y-%m-%d %H:%M:%S %z"))),
        ("core", core),
        ("entry", entry),
        ("inputs", inputs),
        ("install_record", record),
        ("install_version", install.get("version")),
    ])


def recapture(snapshot):
    """按开跑快照中的同一组 resolved 路径重新计算哈希。"""
    def _again(ident):
        return file_identity(ident["resolved"], ident["role"])

    core = OrderedDict((role, _again(ident)) for role, ident in snapshot["core"].items())
    entry = OrderedDict(snapshot["entry"])
    entry["wrapper"] = _again(snapshot["entry"]["wrapper"])
    inputs = OrderedDict((role, _again(ident)) for role, ident in snapshot["inputs"].items())
    record = snapshot.get("install_record")
    if record:
        record = _again(record)
    return OrderedDict([
        ("captured_at", datetime.now().strftime("%Y-%m-%d %H:%M:%S %z")),
        ("core", core),
        ("entry", entry),
        ("inputs", inputs),
        ("install_record", record),
        ("install_version", snapshot.get("install_version")),
    ])


def _same_file_identity(before, after, label):
    if before["resolved"] != after["resolved"]:
        raise IdentityError("%s 路径在运行中改变：%s -> %s" % (label, before["resolved"], after["resolved"]))
    if before["sha256"] != after["sha256"]:
        raise IdentityError("%s 内容在运行中改变：%s 原=%s 现=%s" % (
            label, before["resolved"], before["sha256"], after["sha256"]))
    if before["size"] != after["size"]:
        raise IdentityError("%s 大小在运行中改变：%s" % (label, before["resolved"]))


def compare_execution_identity(before, after=None):
    """结束后比较同一对象快照。after 缺省时按 before 的路径复算。"""
    if after is None:
        after = recapture(before)
    for role in before["core"]:
        if role not in after["core"]:
            raise IdentityError("结束快照缺少核心对象：%s" % role)
        _same_file_identity(before["core"][role], after["core"][role], "核心 " + role)
    if set(after["core"]) - set(before["core"]):
        raise IdentityError("结束快照出现额外核心对象")
    _same_file_identity(before["entry"]["wrapper"], after["entry"]["wrapper"], "当前环境入口 wrapper")
    for role in before["inputs"]:
        if role not in after["inputs"]:
            raise IdentityError("结束快照缺少输入：%s" % role)
        _same_file_identity(before["inputs"][role], after["inputs"][role], "输入 " + role)
    if before.get("install_record") and after.get("install_record"):
        _same_file_identity(before["install_record"], after["install_record"], "安装记录")
    return after


def finalize_if_stable(output_dir, snapshot, write_complete, write_payload):
    """仅在身份不变时写入完成标记。失败不写 complete.done。"""
    output_dir = Path(output_dir)
    try:
        after = compare_execution_identity(snapshot)
    except IdentityError:
        raise
    write_payload(after)
    write_complete()
    if not (output_dir / "complete.done").is_file():
        raise IdentityError("完成标记未能写入")
    return after


def dump_identity(snapshot):
    return json.dumps(snapshot, ensure_ascii=False, indent=2) + "\n"
