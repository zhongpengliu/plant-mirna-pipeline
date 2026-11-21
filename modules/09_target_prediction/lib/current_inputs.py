#!/usr/bin/env python3
"""09 的可配置只读上游契约与身份/哈希核验。

06/07 结果、集合 A 成员表以及本模块 01/03 路径均来自配置，不写死当前树下
并不存在的 modules/06_validation 或日期目录。运行前核验关键文件哈希。
"""
from __future__ import annotations

import argparse
import hashlib
import os
import re
import shlex
import sys
from collections import namedtuple
from pathlib import Path

MODULE_DIR = Path(__file__).resolve().parents[1]
ROOT = Path(__file__).resolve().parents[3]
CONFIG_NAME = "config/current_inputs.env"

InputContract = namedtuple(
    "InputContract",
    "root module_dir quantification validation seta_members seta_features "
    "prepare integrate eight_from_03 routes expected_mature "
    "file_hashes complete_markers config_source",
)


class InputContractError(ValueError):
    """09 输入契约不满足。"""


def sha256_file(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def _parse_kv_file(path):
    values = {}
    with open(str(path)) as handle:
        for lineno, raw in enumerate(handle, 1):
            line = raw.split("#", 1)[0].strip()
            if not line:
                continue
            if "=" not in line:
                raise InputContractError("%s:%s 不是 KEY=VALUE" % (path, lineno))
            key, value = line.split("=", 1)
            values[key.strip()] = value.strip().strip('"').strip("'")
    return values


def _resolve(root, value):
    path = Path(value)
    if not path.is_absolute():
        path = Path(root) / value
    return path


def _routes(value):
    items = tuple(part.strip() for part in str(value).split(",") if part.strip())
    if items != ("from_03",):
        raise InputContractError("当前主分析差异口径只能是 from_03，收到：%s" % (items,))
    return items


def _positive(name, value):
    text = str(value).strip()
    if not text.isdigit() or int(text) < 1:
        raise InputContractError("%s 必须是正整数，收到：%s" % (name, value))
    return int(text)


def _hash_map(values, prefix):
    result = {}
    head = prefix + "_"
    for key, value in values.items():
        if key.startswith(head) and key.endswith("_SHA256"):
            label = key[len(head):-len("_SHA256")].lower()
            result[label] = value.strip().lower()
    return result


DEFAULTS = {'DIFFERENTIAL_ROUTES': 'from_03', 'EIGHT_MAIN_SET': 'A_from03_pure_tier12', 'EIGHT_FROM_03': '', 'EXPECTED_MATURE_SEQUENCES': '0', 'QUANTIFICATION_DIR': '', 'VALIDATION_DIR': '', 'SETA_MEMBERS': '', 'SETA_FEATURES': '', 'TARGET_PREPARE': 'modules/09_target_prediction/01_prepare_inputs/results', 'TARGET_INTEGRATE': 'modules/09_target_prediction/03_integrate/results', 'QUANTIFICATION_MATURE_FA_SHA256': '', 'QUANTIFICATION_MATURE_COUNTS_SHA256': '', 'QUANTIFICATION_MATURE_FEATURES_SHA256': '', 'QUANTIFICATION_ARM_MAP_SHA256': '', 'VALIDATION_MATURE_FA_SHA256': '', 'VALIDATION_REPRESENTATIVES_SHA256': '', 'VALIDATION_OTHER_ARM_FA_SHA256': '', 'SETA_MEMBERS_SHA256': '', 'SETA_FEATURES_SHA256': '', 'VALIDATION_COMPLETE': '', 'QUANTIFICATION_COMPLETE': '', 'VALIDATION_COMPLETE_SHA256': '', 'QUANTIFICATION_COMPLETE_SHA256': ''}


FILE_CHECKS = (
    ("QUANTIFICATION_MATURE_FA_SHA256", "quantification", "mature.fa"),
    ("QUANTIFICATION_MATURE_COUNTS_SHA256", "quantification", "mature_counts.tsv"),
    ("QUANTIFICATION_MATURE_FEATURES_SHA256", "quantification", "mature_features.tsv"),
    ("QUANTIFICATION_ARM_MAP_SHA256", "quantification", "arm_map.tsv"),
    ("VALIDATION_MATURE_FA_SHA256", "validation", "mature.fa"),
    ("VALIDATION_REPRESENTATIVES_SHA256", "validation", "representatives.tsv"),
    ("VALIDATION_OTHER_ARM_FA_SHA256", "validation", "other_arm.fa"),
    ("SETA_MEMBERS_SHA256", "seta_members", None),
    ("SETA_FEATURES_SHA256", "seta_features", None),
)


def load_input_contract(module_dir=None, root=None, environ=None, config_file=None, require_exists=False):
    module_dir = Path(module_dir or MODULE_DIR).resolve()
    root = Path(root or ROOT).resolve()
    environ = environ if environ is not None else os.environ
    values = dict(DEFAULTS)
    sources = ["defaults"]
    path = Path(config_file) if config_file else (module_dir / CONFIG_NAME)
    known = set(DEFAULTS)
    if path.is_file():
        parsed = _parse_kv_file(path)
        unknown = set(parsed) - known
        if unknown:
            raise InputContractError("输入契约文件含未知键：%s（%s）" % (",".join(sorted(unknown)), path))
        values.update(parsed)
        sources.append(str(path))
    env_map = {
        "MIRNA_09_QUANTIFICATION_DIR": "QUANTIFICATION_DIR",
        "MIRNA_09_VALIDATION_DIR": "VALIDATION_DIR",
        "MIRNA_09_SETA_MEMBERS": "SETA_MEMBERS",
        "MIRNA_09_SETA_FEATURES": "SETA_FEATURES",
        "MIRNA_09_TARGET_PREPARE": "TARGET_PREPARE",
        "MIRNA_09_TARGET_INTEGRATE": "TARGET_INTEGRATE",
        "MIRNA_09_EIGHT_FROM_03": "EIGHT_FROM_03",
        "MIRNA_09_DIFFERENTIAL_ROUTES": "DIFFERENTIAL_ROUTES",
        "MIRNA_09_EXPECTED_MATURE": "EXPECTED_MATURE_SEQUENCES",
    }
    for env_key, field in env_map.items():
        if environ.get(env_key):
            values[field] = environ[env_key]
            sources.append(env_key)
    missing=[k for k in ["QUANTIFICATION_DIR","VALIDATION_DIR","SETA_MEMBERS","SETA_FEATURES","EIGHT_FROM_03","VALIDATION_COMPLETE","QUANTIFICATION_COMPLETE"] if not values.get(k)]
    if missing:raise InputContractError("必须显式配置输入："+",".join(missing))
    contract = InputContract(
        root=root,
        module_dir=module_dir,
        quantification=_resolve(root, values["QUANTIFICATION_DIR"]),
        validation=_resolve(root, values["VALIDATION_DIR"]),
        seta_members=_resolve(root, values["SETA_MEMBERS"]),
        seta_features=_resolve(root, values["SETA_FEATURES"]),
        prepare=_resolve(root, values["TARGET_PREPARE"]),
        integrate=_resolve(root, values["TARGET_INTEGRATE"]),
        eight_from_03=_resolve(root, values["EIGHT_FROM_03"]),
        routes=_routes(values["DIFFERENTIAL_ROUTES"]),
        expected_mature=_positive("EXPECTED_MATURE_SEQUENCES", values["EXPECTED_MATURE_SEQUENCES"]),
        file_hashes={key: values[key].lower() for key, _, _ in FILE_CHECKS if values.get(key)},
        complete_markers={
            "validation": (_resolve(root, values["VALIDATION_COMPLETE"]), values.get("VALIDATION_COMPLETE_SHA256", "").lower()),
            "quantification": (_resolve(root, values["QUANTIFICATION_COMPLETE"]), values.get("QUANTIFICATION_COMPLETE_SHA256", "").lower()),
        },
        config_source="+".join(sources),
    )
    if require_exists:
        validate_prepare_contract(contract)
    return contract


def _expect_file(path, digest, label):
    if not Path(path).is_file():
        raise InputContractError("%s 不存在：%s" % (label, path))
    if not re.fullmatch(r"[0-9a-f]{64}",digest or ""):
        raise InputContractError("缺少有效SHA256：%s" % label)
    if digest:
        actual = sha256_file(path)
        if actual != digest:
            raise InputContractError("%s 哈希与契约不符：%s 实际 %s 期望 %s" % (label, path, actual, digest))
    return sha256_file(path) if not digest else digest


def validate_prepare_contract(contract):
    """核验 09/01 所需的已验收 06/07 与集合 A 身份。"""
    if contract.routes != ("from_03",):
        raise InputContractError("差异路线必须仅为 from_03")
    if not contract.quantification.is_dir():
        raise InputContractError("07 定量结果目录不存在：%s" % contract.quantification)
    if not contract.validation.is_dir():
        raise InputContractError("06 验证结果目录不存在：%s" % contract.validation)
    mapping = {
        "QUANTIFICATION_MATURE_FA_SHA256": contract.quantification / "mature.fa",
        "QUANTIFICATION_MATURE_COUNTS_SHA256": contract.quantification / "mature_counts.tsv",
        "QUANTIFICATION_MATURE_FEATURES_SHA256": contract.quantification / "mature_features.tsv",
        "QUANTIFICATION_ARM_MAP_SHA256": contract.quantification / "arm_map.tsv",
        "VALIDATION_MATURE_FA_SHA256": contract.validation / "mature.fa",
        "VALIDATION_REPRESENTATIVES_SHA256": contract.validation / "representatives.tsv",
        "VALIDATION_OTHER_ARM_FA_SHA256": contract.validation / "other_arm.fa",
        "SETA_MEMBERS_SHA256": contract.seta_members,
        "SETA_FEATURES_SHA256": contract.seta_features,
    }
    for key, path in mapping.items():
        _expect_file(path, contract.file_hashes.get(key, ""), key)
    for label, (path, digest) in contract.complete_markers.items():
        _expect_file(path, digest, "%s 完成标记" % label)
    return contract


def validate_link_contract(contract, require_prepare=True):
    if require_prepare:
        if not (contract.prepare / "complete.done").is_file() and not (contract.prepare / "sequences" / "mature.fa").is_file():
            raise InputContractError("09/01 结果不存在：%s" % contract.prepare)
        if not (contract.integrate / "complete.done").is_file():
            raise InputContractError("请先完成 09/03：%s" % contract.integrate)
    if not contract.eight_from_03.is_dir():
        raise InputContractError("已配置的 08 主集合结果不存在：%s" % contract.eight_from_03)
    return contract


def emit_bash(contract):
    values = {
        "QUANTIFICATION_DIR": str(contract.quantification),
        "VALIDATION_DIR": str(contract.validation),
        "SETA_MEMBERS": str(contract.seta_members),
        "SETA_FEATURES": str(contract.seta_features),
        "TARGET_PREPARE": str(contract.prepare),
        "TARGET_INTEGRATE": str(contract.integrate),
        "EIGHT_FROM_03": str(contract.eight_from_03),
        "EXPECTED_MATURE_SEQUENCES": str(contract.expected_mature),
    }
    lines = ["%s=%s" % (key, shlex.quote(value)) for key, value in values.items()]
    lines.append("export " + " ".join(values))
    return "\n".join(lines) + "\n"


def main(argv):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("command", choices=("export", "check"))
    parser.add_argument("--module-dir", type=Path)
    parser.add_argument("--root", type=Path)
    parser.add_argument("--config", type=Path)
    parser.add_argument("--validate-prepare", action="store_true", default=True)
    args = parser.parse_args(argv)
    try:
        contract = load_input_contract(module_dir=args.module_dir, root=args.root, config_file=args.config)
        if args.validate_prepare:
            validate_prepare_contract(contract)
    except InputContractError as error:
        sys.stderr.write("09 输入契约核验失败：%s\n" % error)
        return 2
    if args.command == "export":
        sys.stdout.write(emit_bash(contract))
    else:
        sys.stdout.write("09 输入契约通过：06/07 与集合 A 哈希已核验\n")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
