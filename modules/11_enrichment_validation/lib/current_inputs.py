"""当前 11 的上游输入契约。

路径、差异路线与文件哈希是可验证的配置（模块 config/current_inputs.env，可用环境变量覆盖），
默认仍指向已验收的 09 主集：157 条纯 Tier1/2 成熟序列，转录本 91978，04 仅 from_03。
身份依据已配置的绝对路径、文件存在性、计数和内容哈希，而不是目录名中的日期后缀。
禁止指向本树或冻结 v2.3.0 中官方空的 09，也禁止为迁就官方双路线而加入 from_02。
"""
from collections import namedtuple
import argparse
import hashlib
import os
import re
import sys
from pathlib import Path


MODULE_DIR = Path(__file__).resolve().parents[1]
ROOT = Path(__file__).resolve().parents[3]

DEFAULT_PREPARE = ""
DEFAULT_INTEGRATE = ""
DEFAULT_DIFFERENTIAL = ""
DEFAULT_ROUTES = ("from_03",)
DEFAULT_COMPARISONS = ()
DEFAULT_MATURE = 0
DEFAULT_TRANSCRIPTS = 0
ALLOWED_ROUTES = {"from_03"}
CONFIG_NAME = "config/current_inputs.env"
HASH_KEYS = (
    "MATURE_FA_SHA256",
    "INTEGRATE_TARGET_PAIRS_SHA256",
    "DIFFERENTIAL_SOURCES_SHA256",
    "DIFFERENTIAL_SUMMARY_SHA256",
)

InputContract = namedtuple(
    "InputContract",
    "root module_dir prepare integrate differential routes comparisons "
    "expected_mature expected_transcripts hashes config_source",
)


class InputContractError(ValueError):
    """输入契约不满足。"""


def _resolve(root, value):
    path = Path(value)
    if not path.is_absolute():
        path = Path(root) / value
    return path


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


def _routes(value):
    if isinstance(value, (list, tuple)):
        items = tuple(str(item).strip() for item in value if str(item).strip())
    else:
        items = tuple(part.strip() for part in str(value).split(",") if part.strip())
    if not items:
        raise InputContractError("DIFFERENTIAL_ROUTES 不能为空")
    unknown = [item for item in items if item not in ALLOWED_ROUTES]
    if unknown:
        raise InputContractError(
            "差异路线不被当前主分析接受：%s（仅允许 %s，不会为迁就官方双路线添加 from_02）"
            % (",".join(unknown), ",".join(sorted(ALLOWED_ROUTES)))
        )
    if items != ("from_03",):
        raise InputContractError("当前主分析差异口径只能是 from_03，收到：%s" % (items,))
    return items


def _comparisons(value):
    if isinstance(value, (list, tuple)):
        items = tuple(str(item).strip() for item in value if str(item).strip())
    else:
        items = tuple(part.strip() for part in str(value).split(",") if part.strip())
    if not items or len(items)!=len(set(x.upper() for x in items)) or any(not re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_.-]*',x) for x in items):
        raise InputContractError('比较集合必须非空、唯一且使用安全ID')
    return items


def _positive(name, value):
    text = str(value).strip()
    if not text.isdigit() or int(text) < 1:
        raise InputContractError("%s 必须是正整数，收到：%s" % (name, value))
    return int(text)


def _sha256(path):
    digest = hashlib.sha256()
    with open(str(path), "rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def load_input_contract(module_dir=None, root=None, environ=None, config_file=None, require_exists=False):
    """读取并校验输入契约。默认与已验收 09 主集一致。"""
    module_dir = Path(module_dir or MODULE_DIR).resolve()
    root = Path(root or ROOT).resolve()
    environ = environ if environ is not None else os.environ
    values = {
        "TARGET_PREPARE": DEFAULT_PREPARE,
        "TARGET_INTEGRATE": DEFAULT_INTEGRATE,
        "TARGET_DIFFERENTIAL": DEFAULT_DIFFERENTIAL,
        "DIFFERENTIAL_ROUTES": ",".join(DEFAULT_ROUTES),
        "EXPECTED_COMPARISONS": ",".join(DEFAULT_COMPARISONS),
        "EXPECTED_MATURE_SEQUENCES": str(DEFAULT_MATURE),
        "EXPECTED_TRANSCRIPTS": str(DEFAULT_TRANSCRIPTS),
    }
    for key in HASH_KEYS:
        values[key] = ""
    sources = ["defaults"]
    path = Path(config_file) if config_file else (module_dir / CONFIG_NAME)
    if path.is_file():
        parsed = _parse_kv_file(path)
        unknown = {k for k in set(parsed)-set(values) if not re.fullmatch(r"FROM03_[A-Z0-9_.-]+_PAIRS_SHA256",k)}
        if unknown:
            raise InputContractError("输入契约文件含未知键：%s（%s）" % (",".join(sorted(unknown)), path))
        values.update(parsed)
        sources.append(str(path))
    env_map = {
        "MIRNA_11_TARGET_PREPARE": "TARGET_PREPARE",
        "MIRNA_11_TARGET_INTEGRATE": "TARGET_INTEGRATE",
        "MIRNA_11_TARGET_DIFFERENTIAL": "TARGET_DIFFERENTIAL",
        "MIRNA_11_DIFFERENTIAL_ROUTES": "DIFFERENTIAL_ROUTES",
        "MIRNA_11_EXPECTED_COMPARISONS": "EXPECTED_COMPARISONS",
        "MIRNA_11_EXPECTED_MATURE": "EXPECTED_MATURE_SEQUENCES",
        "MIRNA_11_EXPECTED_TRANSCRIPTS": "EXPECTED_TRANSCRIPTS",
    }
    dynamic={k for k in values if re.fullmatch(r"FROM03_[A-Z0-9_.-]+_PAIRS_SHA256",k)}
    for name in environ:
        k=name.removeprefix('MIRNA_11_') if hasattr(name,'removeprefix') else name[len('MIRNA_11_'):] if name.startswith('MIRNA_11_') else ''
        if re.fullmatch(r"FROM03_[A-Z0-9_.-]+_PAIRS_SHA256",k):dynamic.add(k)
    for key in set(HASH_KEYS)|dynamic:
        env_map["MIRNA_11_" + key] = key
    for env_key, field in env_map.items():
        if environ.get(env_key):
            values[field] = environ[env_key]
            sources.append(env_key)
    missing=[k for k in ["TARGET_PREPARE","TARGET_INTEGRATE","TARGET_DIFFERENTIAL"] if not values.get(k)]
    if missing:raise InputContractError("必须显式配置输入："+",".join(missing))
    hashes = {key: values[key].strip().lower() for key in set(HASH_KEYS)|dynamic if values.get(key,"").strip()}
    contract = InputContract(
        root=root,
        module_dir=module_dir,
        prepare=_resolve(root, values["TARGET_PREPARE"]),
        integrate=_resolve(root, values["TARGET_INTEGRATE"]),
        differential=_resolve(root, values["TARGET_DIFFERENTIAL"]),
        routes=_routes(values["DIFFERENTIAL_ROUTES"]),
        comparisons=_comparisons(values["EXPECTED_COMPARISONS"]),
        expected_mature=_positive("EXPECTED_MATURE_SEQUENCES", values["EXPECTED_MATURE_SEQUENCES"]),
        expected_transcripts=_positive("EXPECTED_TRANSCRIPTS", values["EXPECTED_TRANSCRIPTS"]),
        hashes=hashes,
        config_source="+".join(sources),
    )
    if require_exists:
        validate_input_contract(contract)
    return contract


def count_fasta_headers(path, limit=None):
    """只计 FASTA 标题行。limit 用于测试夹具；正式计数只对小型 mature.fa。"""
    count = 0
    with open(str(path)) as handle:
        for line in handle:
            if line.startswith(">"):
                count += 1
                if limit is not None and count > limit:
                    break
    return count


def _require_hash(contract, key, path):
    expected = contract.hashes.get(key)
    if not expected:
        raise InputContractError("契约缺少 %s，不能跳过哈希核验：%s" % (key, path))
    if not path.is_file():
        raise InputContractError("待核验文件不存在：%s" % path)
    got = _sha256(path)
    if got != expected:
        raise InputContractError("%s 哈希不匹配：got=%s expect=%s（%s）" % (key, got, expected, path))
    return got


def validate_input_contract(contract, mature_count=None, transcript_count=None, check_hashes=True):
    """失败即停：路径存在、仅 from_03、成熟序列计数与已配置哈希一致。"""
    if contract.routes != ("from_03",):
        raise InputContractError("差异路线必须仅为 from_03")
    for label, path in (
        ("09/01 参考", contract.prepare),
        ("09/03 整合", contract.integrate),
        ("09/04 差异", contract.differential),
    ):
        if not path.is_dir():
            raise InputContractError("%s 目录不存在：%s" % (label, path))
    mature = contract.prepare / "sequences" / "mature.fa"
    transcripts = contract.prepare / "sequences" / "transcripts.fa"
    pairs = contract.integrate / "final" / "target_pairs.tsv"
    if not mature.is_file():
        raise InputContractError("成熟序列不存在：%s" % mature)
    if not transcripts.is_file():
        raise InputContractError("转录本不存在：%s" % transcripts)
    if not pairs.is_file():
        raise InputContractError("缺少 09/03 靶标总表：%s" % pairs)
    if not (contract.integrate / "complete.done").is_file():
        raise InputContractError("缺少 09/03 完成标记：%s" % (contract.integrate / "complete.done"))
    if not (contract.differential / "complete.done").is_file():
        raise InputContractError("缺少 09/04 完成标记：%s" % (contract.differential / "complete.done"))
    from_03 = contract.differential / "from_03"
    from_02 = contract.differential / "from_02"
    if not from_03.is_dir():
        raise InputContractError("差异结果没有 from_03：%s" % from_03)
    if from_02.exists():
        raise InputContractError("当前 09/04 出现 from_02，与主分析口径不符：%s" % from_02)
    extra_routes = [
        item.name for item in contract.differential.iterdir()
        if item.is_dir() and item.name.startswith("from_") and item.name not in contract.routes
    ]
    if extra_routes:
        raise InputContractError("09/04 出现未授权差异路线：%s" % ",".join(sorted(extra_routes)))
    for comparison in contract.comparisons:
        target = from_03 / comparison / "target_pairs.tsv"
        if not target.is_file():
            raise InputContractError("缺少比较 %s 的 target_pairs.tsv：%s" % (comparison, target))
    unexpected = [
        item.name for item in from_03.iterdir()
        if item.is_dir() and item.name not in contract.comparisons
    ]
    if unexpected:
        raise InputContractError("09/04 from_03 出现未契约比较：%s" % ",".join(sorted(unexpected)))
    if mature_count is None:
        mature_count = count_fasta_headers(mature)
    if mature_count != contract.expected_mature:
        raise InputContractError(
            "成熟序列条数是 %s，契约要求 %s（%s）" % (mature_count, contract.expected_mature, mature)
        )
    if transcript_count is not None and transcript_count != contract.expected_transcripts:
        raise InputContractError(
            "转录本条数是 %s，契约要求 %s" % (transcript_count, contract.expected_transcripts)
        )
    if check_hashes:
        if not contract.hashes:
            raise InputContractError("正式核验必须提供输入文件哈希，不能跳过身份检查")
        _require_hash(contract, "MATURE_FA_SHA256", mature)
        _require_hash(contract, "INTEGRATE_TARGET_PAIRS_SHA256", pairs)
        _require_hash(contract, "DIFFERENTIAL_SOURCES_SHA256", contract.differential / "sources.json")
        _require_hash(contract, "DIFFERENTIAL_SUMMARY_SHA256", contract.differential / "SUMMARY.tsv")
        for comparison in contract.comparisons:
            _require_hash(contract, "FROM03_"+comparison.upper()+"_PAIRS_SHA256", from_03 / comparison / "target_pairs.tsv")
    return contract


def reference_identity(contract):
    """用已配置的绝对路径和哈希做身份，而不是目录名后缀。"""
    return {
        "prepare": str(contract.prepare.resolve()),
        "integrate": str(contract.integrate.resolve()),
        "differential": str(contract.differential.resolve()),
        "routes": list(contract.routes),
        "comparisons": list(contract.comparisons),
        "expected_mature": contract.expected_mature,
        "expected_transcripts": contract.expected_transcripts,
        "hashes": dict(contract.hashes),
    }


def main(argv):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("command", choices=("check", "export"))
    parser.add_argument("--module-dir", type=Path)
    parser.add_argument("--root", type=Path)
    parser.add_argument("--config", type=Path)
    args = parser.parse_args(argv)
    try:
        contract = load_input_contract(
            module_dir=args.module_dir, root=args.root, config_file=args.config, require_exists=True
        )
    except InputContractError as error:
        sys.stderr.write("11 输入契约核验失败：%s\n" % error)
        return 2
    if args.command == "export":
        print("TARGET_PREPARE=%s" % contract.prepare)
        print("TARGET_INTEGRATE=%s" % contract.integrate)
        print("TARGET_DIFFERENTIAL=%s" % contract.differential)
        print("DIFFERENTIAL_ROUTES=%s" % ",".join(contract.routes))
        print("EXPECTED_COMPARISONS=%s" % ",".join(contract.comparisons))
        print("EXPECTED_MATURE_SEQUENCES=%s" % contract.expected_mature)
        print("EXPECTED_TRANSCRIPTS=%s" % contract.expected_transcripts)
    else:
        sys.stdout.write(
            "11 输入契约通过：09 仅 from_03、成熟序列 %s、已核验输入哈希\n" % contract.expected_mature
        )
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
