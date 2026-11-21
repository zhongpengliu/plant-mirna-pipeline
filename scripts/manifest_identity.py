#!/usr/bin/env python3
"""清单路径解析与身份/哈希核验（跨工程根通用）。

sources.json 中的相对路径属于【清单所在的上游工程根】或契约中已配置的
绝对上游树，不能一律拼到当前消费树的根。绝对路径按记录使用。
核验必须核对内容哈希，不得跳过或放宽。
"""
from __future__ import annotations

import hashlib
import json
from pathlib import Path


class ManifestIdentityError(ValueError):
    """清单路径解析或哈希核验失败。"""


def sha256_file(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def is_project_root(path):
    path = Path(path)
    return (path / "scripts" / "project.sh").is_file() and (path / "modules").is_dir()


def _contained_in(path, root):
    try:
        Path(path).resolve().relative_to(Path(root).resolve())
        return True
    except (ValueError, OSError):
        return False


def unique_paths(paths):
    seen = set()
    result = []
    for raw in paths:
        if raw is None or str(raw).strip() == "":
            continue
        path = Path(raw)
        try:
            key = str(path.resolve())
        except OSError:
            key = str(path)
        if key in seen:
            continue
        seen.add(key)
        result.append(path)
    return result


def project_root_for(path, configured_roots=None):
    """确定清单或结果目录所属的工程根。

    优先使用包含该路径的、已配置绝对上游树（取最长匹配），
    否则沿父目录查找含 scripts/project.sh 与 modules/ 的工程根。
    不会把【未包含该清单的当前消费树】当作所属根。
    """
    path = Path(path)
    try:
        path = path.resolve()
    except OSError:
        path = path if path.is_absolute() else Path.cwd() / path
    start = path if path.is_dir() else path.parent
    matches = [Path(root).resolve() for root in unique_paths(configured_roots or ()) if _contained_in(start, root)]
    if matches:
        return max(matches, key=lambda item: len(str(item)))
    current = start
    while True:
        if is_project_root(current):
            return current
        if current.parent == current:
            break
        current = current.parent
    raise ManifestIdentityError("无法确定清单所属工程根：%s" % path)


def resolve_recorded_path(name, manifest_path, configured_roots=None, configured_files=None):
    """解析清单中记录的路径：绝对路径原样使用，相对路径相对所属工程根。

    所属根上不存在时，仅在已配置的上游工程根或可验证的契约绝对路径中继续查找；
    不回退到任意消费树根，也不按哈希全盘搜索。
    """
    recorded = Path(name)
    if recorded.is_absolute():
        return recorded
    manifest_path = Path(manifest_path)
    owner = None
    try:
        owner = project_root_for(manifest_path, configured_roots=configured_roots)
    except ManifestIdentityError:
        owner = None
    if owner is not None:
        primary = owner / recorded
        if primary.exists():
            return primary
    found = []
    for root in unique_paths(configured_roots or ()):
        alternative = Path(root) / recorded
        if alternative.exists():
            found.append(alternative)
    suffix = "/" + recorded.as_posix()
    for raw in configured_files or ():
        candidate = Path(raw)
        if not candidate.exists():
            continue
        text = candidate.as_posix()
        if text.endswith(suffix) or candidate.name == recorded.name:
            found.append(candidate)
    unique = unique_paths(found)
    if len(unique) == 1:
        return unique[0]
    if len(unique) > 1:
        raise ManifestIdentityError(
            "相对路径 %s 在多个已配置上游位置都能解析，请在契约中给出唯一工程根或绝对路径：%s"
            % (name, ", ".join(str(item) for item in unique))
        )
    hint = "清单所属工程根 %s" % owner if owner is not None else "未能定位清单所属工程根"
    raise ManifestIdentityError(
        "无法解析清单中的相对路径：%s（%s，且未在已配置上游树中找到）"
        % (name, hint)
    )


def verify_source_manifest(
    folder,
    sources,
    configured_roots=None,
    configured_files=None,
    require_complete=True,
    complete_name="complete.done",
):
    """核验一步结果的 sources.json：路径按所属工程根解析，哈希必须一致。"""
    folder = Path(folder)
    if require_complete and not (folder / complete_name).is_file():
        raise ManifestIdentityError("请先完成：%s" % folder)
    manifest = folder / "sources.json"
    if not manifest.is_file():
        raise ManifestIdentityError("缺少输入来源指纹：%s" % manifest)
    data = json.loads(manifest.read_text())
    hashes = data.get("source_sha256", {})
    if not hashes:
        raise ManifestIdentityError("缺少输入来源指纹：%s" % manifest)
    roots = list(configured_roots or ())
    recorded_root = data.get("project_root") or data.get("tree_root")
    if recorded_root:
        roots = [recorded_root] + roots
    for name, expected in hashes.items():
        path = resolve_recorded_path(
            name,
            manifest,
            configured_roots=roots,
            configured_files=configured_files,
        )
        if not path.is_file():
            raise ManifestIdentityError("来源文件不存在：%s（清单记录：%s）" % (path, name))
        actual = sha256_file(path)
        if actual != expected:
            raise ManifestIdentityError("上游输入已变化，请重跑相应步骤：%s" % path)
        sources[str(path)] = actual
    sources[str(manifest.resolve() if manifest.exists() else manifest)] = sha256_file(manifest)
    return data


def roots_for_existing_paths(paths, configured_roots=None):
    """从已配置的绝对数据路径推断它们所属的上游工程根。"""
    roots = list(configured_roots or ())
    for raw in paths:
        path = Path(raw)
        if not path.exists():
            continue
        try:
            roots.append(project_root_for(path, configured_roots=configured_roots))
        except ManifestIdentityError:
            continue
    return unique_paths(roots)


def digest_for_configured_path(hashes, configured_path, actual_digest=None):
    """从来源哈希表中定位已配置文件的校验值，按路径解析或内容匹配。"""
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
        raise ManifestIdentityError("来源记录中同一参考文件出现多个不同哈希：%s" % configured)
    if actual_digest:
        matches = [digest for digest in hashes.values() if digest == actual_digest]
        if matches:
            return actual_digest
    raise ManifestIdentityError("无法在来源记录中定位已配置参考：%s" % configured)

