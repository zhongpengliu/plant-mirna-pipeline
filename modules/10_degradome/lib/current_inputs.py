"""当前 10 的上游输入契约。

路径与差异路线是可验证的配置（模块 config/current_inputs.env，可用环境变量覆盖），
默认仍指向已验收的 09 主集：157 条纯 Tier1/2 成熟序列，转录本 91978，04 仅 from_03。
身份依据已配置的绝对路径、文件存在性和计数，而不是目录名中的日期后缀。
官方 09/10 不是当前入口。禁止为迁就官方双路线而加入无效的 from_02。
"""
from collections import namedtuple
import os
from pathlib import Path


MODULE_DIR = Path(__file__).resolve().parents[1]
ROOT = Path(__file__).resolve().parents[3]

DEFAULT_PREPARE = "modules/_09_tier12_20261119/01_prepare_inputs/results"
DEFAULT_INTEGRATE = "modules/_09_tier12_20261119/03_integrate/results"
DEFAULT_DIFFERENTIAL = "modules/_09_tier12_20261119/04_filter_differential/results"
DEFAULT_ROUTES = ("from_03",)
DEFAULT_MATURE = 157
DEFAULT_TRANSCRIPTS = 91978
ALLOWED_ROUTES = {"from_03"}
CONFIG_NAME = "config/current_inputs.env"

InputContract = namedtuple(
    "InputContract",
    "root module_dir prepare integrate differential routes "
    "expected_mature expected_transcripts config_source",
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


def _positive(name, value):
    text = str(value).strip()
    if not text.isdigit() or int(text) < 1:
        raise InputContractError("%s 必须是正整数，收到：%s" % (name, value))
    return int(text)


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
        "EXPECTED_MATURE_SEQUENCES": str(DEFAULT_MATURE),
        "EXPECTED_TRANSCRIPTS": str(DEFAULT_TRANSCRIPTS),
    }
    sources = ["defaults"]
    path = Path(config_file) if config_file else (module_dir / CONFIG_NAME)
    if path.is_file():
        parsed = _parse_kv_file(path)
        unknown = set(parsed) - set(values)
        if unknown:
            raise InputContractError("输入契约文件含未知键：%s（%s）" % (",".join(sorted(unknown)), path))
        values.update(parsed)
        sources.append(str(path))
    env_map = {
        "MIRNA_10_TARGET_PREPARE": "TARGET_PREPARE",
        "MIRNA_10_TARGET_INTEGRATE": "TARGET_INTEGRATE",
        "MIRNA_10_TARGET_DIFFERENTIAL": "TARGET_DIFFERENTIAL",
        "MIRNA_10_DIFFERENTIAL_ROUTES": "DIFFERENTIAL_ROUTES",
        "MIRNA_10_EXPECTED_MATURE": "EXPECTED_MATURE_SEQUENCES",
        "MIRNA_10_EXPECTED_TRANSCRIPTS": "EXPECTED_TRANSCRIPTS",
    }
    for env_key, field in env_map.items():
        if environ.get(env_key):
            values[field] = environ[env_key]
            sources.append(env_key)
    contract = InputContract(
        root=root,
        module_dir=module_dir,
        prepare=_resolve(root, values["TARGET_PREPARE"]),
        integrate=_resolve(root, values["TARGET_INTEGRATE"]),
        differential=_resolve(root, values["TARGET_DIFFERENTIAL"]),
        routes=_routes(values["DIFFERENTIAL_ROUTES"]),
        expected_mature=_positive("EXPECTED_MATURE_SEQUENCES", values["EXPECTED_MATURE_SEQUENCES"]),
        expected_transcripts=_positive("EXPECTED_TRANSCRIPTS", values["EXPECTED_TRANSCRIPTS"]),
        config_source="+".join(sources),
    )
    if require_exists:
        validate_input_contract(contract)
    return contract


def count_fasta_headers(path, limit=None):
    """只计 FASTA 标题行。limit 用于测试夹具；正式计数不在登录节点扫描巨大文件。"""
    count = 0
    with open(str(path)) as handle:
        for line in handle:
            if line.startswith(">"):
                count += 1
                if limit is not None and count > limit:
                    break
    return count


def validate_input_contract(contract, mature_count=None, transcript_count=None, prepared_manifest=None):
    """失败即停：路径存在、仅 from_03、成熟序列与转录本计数一致。"""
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
    if not mature.is_file():
        raise InputContractError("成熟序列不存在：%s" % mature)
    if not transcripts.is_file():
        raise InputContractError("转录本不存在：%s" % transcripts)
    from_03 = contract.differential / "from_03"
    from_02 = contract.differential / "from_02"
    if not from_03.is_dir():
        raise InputContractError("差异结果没有 from_03：%s" % from_03)
    if from_02.exists():
        raise InputContractError("当前 09/04 出现 from_02，与主分析口径不符：%s" % from_02)
    if mature_count is None:
        # mature.fa 很小（157 条），可在登录节点计数。
        mature_count = count_fasta_headers(mature)
    if mature_count != contract.expected_mature:
        raise InputContractError(
            "成熟序列条数是 %s，契约要求 %s（%s）" % (mature_count, contract.expected_mature, mature)
        )
    if transcript_count is None and prepared_manifest:
        try:
            transcript_count = int(prepared_manifest["references"]["transcript"]["exported_count"])
        except (KeyError, TypeError, ValueError):
            transcript_count = None
    if transcript_count is not None and transcript_count != contract.expected_transcripts:
        raise InputContractError(
            "转录本条数是 %s，契约要求 %s" % (transcript_count, contract.expected_transcripts)
        )
    return contract


def reference_identity(contract):
    """用已配置的绝对路径做身份，而不是目录名后缀。"""
    return {
        "prepare": str(contract.prepare.resolve()),
        "integrate": str(contract.integrate.resolve()),
        "differential": str(contract.differential.resolve()),
        "routes": list(contract.routes),
        "expected_mature": contract.expected_mature,
        "expected_transcripts": contract.expected_transcripts,
    }


def digest_for_configured_path(hashes, configured_path, actual_digest=None):
    """从来源哈希表中定位已配置文件的校验值，按路径解析或内容匹配，不用日期后缀规则。"""
    configured = Path(configured_path)
    candidates = {str(configured)}
    try:
        candidates.add(str(configured.resolve()))
    except OSError:
        pass
    found = []
    for name, digest in hashes.items():
        key = Path(name)
        if str(key) in candidates:
            found.append(digest)
            continue
        try:
            if key.is_absolute() and configured.exists() and key.resolve() == configured.resolve():
                found.append(digest)
        except OSError:
            continue
    unique = set(found)
    if len(unique) == 1:
        return unique.pop()
    if len(unique) > 1:
        raise InputContractError("来源记录中同一参考文件出现多个不同哈希：%s" % configured)
    if actual_digest:
        matches = [digest for digest in hashes.values() if digest == actual_digest]
        if matches:
            return actual_digest
    raise InputContractError("无法在来源记录中定位已配置参考：%s" % configured)


# 默认契约（与 config/current_inputs.env 一致），供 02 prepare.py 的 import 默认值保持稳定。
_DEFAULT_CONTRACT = load_input_contract(require_exists=False)
CURRENT_09_PREPARE = _DEFAULT_CONTRACT.prepare
CURRENT_09_INTEGRATE = _DEFAULT_CONTRACT.integrate
CURRENT_09_DIFFERENTIAL = _DEFAULT_CONTRACT.differential
DIFFERENTIAL_ROUTES = _DEFAULT_CONTRACT.routes
# 保留名称仅作兼容说明：不再把它当作通用身份规则。
CURRENT_09_NAME = Path(DEFAULT_PREPARE).parts[1] if len(Path(DEFAULT_PREPARE).parts) > 1 else ""
REFERENCE_PATH_SUFFIX = None
