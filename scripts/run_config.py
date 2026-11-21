#!/usr/bin/env python3
"""运行资源契约：工程默认、显式运行覆盖、作业分配的统一优先级。

加载顺序（后者覆盖前者）：
  1. 工程默认：scripts/project.sh 读取模块 config.sh（若有）与 config/project.env
  2. 显式运行覆盖：MIRNA_RUN_CONTRACT 文件，再被环境变量
     MIRNA_RUN_THREADS、MIRNA_RUN_MEMORY_GB 覆盖
  3. 若在 Slurm 作业内，有效线程/内存必须与分配一致，且不得超配

未设置运行覆盖时，settings() / project.sh 的返回值与加入本契约前相同。
计算步骤必须调用 effective_compute_resources()：无作业分配且无显式覆盖时
拒绝按 project.env 的默认大资源在登录节点重跑。

本模块只处理资源契约，不安装软件、不读写官方结果。
"""
from __future__ import print_function

import argparse
import os
import re
import sys
from collections import namedtuple


RunOverlay = namedtuple("RunOverlay", "threads memory_gb source")
ComputeResources = namedtuple(
    "ComputeResources",
    "threads memory_gb heap_gb source slurm_cpus slurm_memory_gb java_tool_options",
)

_POSITIVE = re.compile(r"^[1-9][0-9]*$")
# 堆公式与 10/03 原实现一致：heap = memory * 3 // 4，且必须留出进程/系统开销。
HEAP_NUMERATOR = 3
HEAP_DENOMINATOR = 4
MIN_MEMORY_GB = 4
MIN_HEAP_OVERHEAD_GB = 1
RUN_THREAD_KEYS = ("MIRNA_RUN_THREADS",)
RUN_MEMORY_KEYS = ("MIRNA_RUN_MEMORY_GB",)
CONTRACT_ENV = "MIRNA_RUN_CONTRACT"
PASSTHROUGH_ENV = ("MIRNA_RUN_THREADS", "MIRNA_RUN_MEMORY_GB", "MIRNA_RUN_CONTRACT")


class ResourceContractError(ValueError):
    """资源契约不满足，应非零退出。"""


def _as_int(name, value):
    text = str(value).strip()
    if not _POSITIVE.fullmatch(text):
        raise ResourceContractError("%s 必须是正整数，收到：%s" % (name, value))
    return int(text)


def parse_contract_file(path):
    """读取运行覆盖文件。只接受 THREADS/MEMORY 相关键，拒绝未知键。"""
    values = {}
    with open(path) as handle:
        for lineno, raw in enumerate(handle, 1):
            line = raw.split("#", 1)[0].strip()
            if not line:
                continue
            if "=" not in line:
                raise ResourceContractError("%s:%s 不是 KEY=VALUE" % (path, lineno))
            key, value = line.split("=", 1)
            key, value = key.strip(), value.strip().strip('"').strip("'")
            if key in ("MIRNA_RUN_THREADS", "THREADS"):
                values["threads"] = _as_int("THREADS", value)
            elif key in ("MIRNA_RUN_MEMORY_GB", "MEMORY_GB"):
                values["memory_gb"] = _as_int("MEMORY_GB", value)
            else:
                raise ResourceContractError("%s:%s 含未知键：%s" % (path, lineno, key))
    if "threads" not in values or "memory_gb" not in values:
        raise ResourceContractError("运行覆盖文件必须同时给出 THREADS 与 MEMORY_GB：%s" % path)
    return values


def read_run_overlay(environ=None):
    """解析显式运行覆盖。无覆盖时返回 None。环境变量优先于契约文件。"""
    environ = environ if environ is not None else os.environ
    values = {}
    source_parts = []
    contract = (environ.get(CONTRACT_ENV) or "").strip()
    if contract:
        parsed = parse_contract_file(contract)
        values.update(parsed)
        source_parts.append("contract_file")
    if environ.get("MIRNA_RUN_THREADS"):
        values["threads"] = _as_int("MIRNA_RUN_THREADS", environ["MIRNA_RUN_THREADS"])
        source_parts.append("MIRNA_RUN_THREADS")
    if environ.get("MIRNA_RUN_MEMORY_GB"):
        values["memory_gb"] = _as_int("MIRNA_RUN_MEMORY_GB", environ["MIRNA_RUN_MEMORY_GB"])
        source_parts.append("MIRNA_RUN_MEMORY_GB")
    if not values:
        return None
    if "threads" not in values or "memory_gb" not in values:
        raise ResourceContractError("运行覆盖必须同时给出线程和内存（GiB）")
    return RunOverlay(values["threads"], values["memory_gb"], "+".join(source_parts))


def apply_run_overlay(config, environ=None):
    """把显式运行覆盖应用到 settings()/project.sh 得到的配置字典。无覆盖则原样返回。"""
    overlay = read_run_overlay(environ)
    if overlay is None:
        return dict(config)
    updated = dict(config)
    updated["MIRNA_THREADS"] = str(overlay.threads)
    updated["MIRNA_MEMORY_GB"] = str(overlay.memory_gb)
    updated["MIRNA_RUN_THREADS"] = str(overlay.threads)
    updated["MIRNA_RUN_MEMORY_GB"] = str(overlay.memory_gb)
    updated["MIRNA_RUN_OVERLAY_SOURCE"] = overlay.source
    return updated


def paresnip2_heap_gb(memory_gb):
    """PAREsnip2 JVM 堆（GiB）。必须小于内存预算，为原生程序和系统留出开销。"""
    memory_gb = int(memory_gb)
    if memory_gb < MIN_MEMORY_GB:
        raise ResourceContractError("降解分析内存预算至少 %sGiB，收到：%s" % (MIN_MEMORY_GB, memory_gb))
    heap = max(1, memory_gb * HEAP_NUMERATOR // HEAP_DENOMINATOR)
    if heap >= memory_gb or (memory_gb - heap) < MIN_HEAP_OVERHEAD_GB:
        raise ResourceContractError(
            "JVM 堆 %sGiB 未为进程和系统留出至少 %sGiB 开销（内存预算 %sGiB）"
            % (heap, MIN_HEAP_OVERHEAD_GB, memory_gb)
        )
    return heap


def java_tool_options(heap_gb):
    return "-Xmx%sg -Djava.awt.headless=true" % int(heap_gb)


def parse_slurm_cpus(environ):
    for key in ("SLURM_CPUS_PER_TASK", "SLURM_CPUS_ON_NODE", "SLURM_JOB_CPUS_PER_NODE"):
        raw = (environ.get(key) or "").strip()
        if not raw:
            continue
        # SLURM_JOB_CPUS_PER_NODE 可能为 16 或 16(x2)
        match = re.match(r"^([1-9][0-9]*)", raw)
        if match:
            return int(match.group(1))
    return None


def _mem_to_gb(raw):
    text = str(raw).strip().upper().replace(" ", "")
    if not text:
        return None
    factor_gb = None
    if text.endswith("T"):
        number, factor_gb = text[:-1], 1024
    elif text.endswith("G"):
        number, factor_gb = text[:-1], 1
    elif text.endswith("M"):
        number, factor_gb = text[:-1], 1.0 / 1024
    elif text.endswith("K"):
        number, factor_gb = text[:-1], 1.0 / (1024 * 1024)
    elif text.endswith("N"):  # sacct 风格 128Gn 的 n 不在环境变量中，防御
        number, factor_gb = text[:-1], 1
    else:
        number = text
        value = _as_int("SLURM_MEM", number)
        # 无单位时：大于 2048 视为 MiB（Slurm 常见），否则视为 GiB
        return value // 1024 if value > 2048 else value
    if not re.match(r"^[0-9]+(\.[0-9]+)?$", number):
        raise ResourceContractError("无法解析 Slurm 内存值：%s" % raw)
    return int(float(number) * factor_gb)


def parse_slurm_memory_gb(environ):
    for key in ("SLURM_MEM_PER_NODE", "SLURM_JOB_MEM", "SLURM_MEM_PER_CPU"):
        raw = (environ.get(key) or "").strip()
        if not raw:
            continue
        gb = _mem_to_gb(raw)
        if key == "SLURM_MEM_PER_CPU" and gb is not None:
            cpus = parse_slurm_cpus(environ) or 1
            gb = int(gb * cpus)
        return gb
    return None


def _allocation_consistent(requested_gb, slurm_gb):
    """Slurm 可能用 1000 或 1024 进制报告内存。允许与申请值相差不超过 1GiB 且不超过 5%。"""
    if slurm_gb is None or requested_gb is None:
        return False
    if slurm_gb == requested_gb:
        return True
    if slurm_gb < requested_gb:
        return False
    return (slurm_gb - requested_gb) <= max(1, int(round(requested_gb * 0.05)))


def effective_compute_resources(config, environ=None, require_allocation=True):
    """计算步骤的有效线程、内存和 JVM 堆。"""
    environ = environ if environ is not None else os.environ
    overlay = read_run_overlay(environ)
    try:
        threads = _as_int("MIRNA_THREADS", config["MIRNA_THREADS"])
        memory = _as_int("MIRNA_MEMORY_GB", config["MIRNA_MEMORY_GB"])
    except KeyError as exc:
        raise ResourceContractError("配置缺少 %s" % exc)
    slurm_job = bool((environ.get("SLURM_JOB_ID") or "").strip())
    slurm_cpus = parse_slurm_cpus(environ) if slurm_job else None
    slurm_mem = parse_slurm_memory_gb(environ) if slurm_job else None

    if require_allocation and not slurm_job and overlay is None:
        raise ResourceContractError(
            "拒绝在无作业分配且无显式运行覆盖（MIRNA_RUN_THREADS/MIRNA_RUN_MEMORY_GB）时"
            "按工程默认资源运行计算（当前有效值 %s 线程 / %sGiB）" % (threads, memory)
        )
    if overlay is not None and (threads != overlay.threads or memory != overlay.memory_gb):
        raise ResourceContractError(
            "settings 有效资源 %s 线程 / %sGiB 与运行覆盖 %s 线程 / %sGiB 不一致"
            % (threads, memory, overlay.threads, overlay.memory_gb)
        )
    if slurm_job:
        if slurm_cpus is not None and threads > slurm_cpus:
            raise ResourceContractError("线程 %s 超过 Slurm CPU 分配 %s" % (threads, slurm_cpus))
        if slurm_cpus is not None and threads != slurm_cpus:
            raise ResourceContractError("有效线程 %s 必须与 Slurm 分配 %s 一致" % (threads, slurm_cpus))
        if slurm_mem is not None and memory > slurm_mem and not _allocation_consistent(memory, slurm_mem):
            raise ResourceContractError("内存 %sGiB 超过 Slurm 分配 %sGiB" % (memory, slurm_mem))
        if slurm_mem is not None and not _allocation_consistent(memory, slurm_mem) and memory != slurm_mem:
            raise ResourceContractError("有效内存 %sGiB 必须与 Slurm 分配 %sGiB 一致" % (memory, slurm_mem))
    heap = paresnip2_heap_gb(memory)
    source = "project_default"
    if overlay is not None and slurm_job:
        source = "run_overlay+slurm"
    elif overlay is not None:
        source = "run_overlay"
    elif slurm_job:
        source = "slurm_defaults"
    return ComputeResources(
        threads, memory, heap, source, slurm_cpus, slurm_mem, java_tool_options(heap)
    )


def parse_sbatch_resources(script_path):
    """从提交脚本读取 #SBATCH --cpus-per-task 与 --mem，供预检对齐。"""
    cpus = mem = None
    with open(script_path) as handle:
        for raw in handle:
            line = raw.strip()
            if not line.startswith("#SBATCH"):
                continue
            body = line[len("#SBATCH"):].strip()
            if body.startswith("--cpus-per-task="):
                cpus = _as_int("cpus-per-task", body.split("=", 1)[1])
            elif body.startswith("--mem="):
                mem = _mem_to_gb(body.split("=", 1)[1])
            elif body.startswith("--cpus-per-task") or body.startswith("-c"):
                parts = body.split()
                if len(parts) >= 2:
                    cpus = _as_int("cpus-per-task", parts[1])
            elif body.startswith("--mem") and not body.startswith("--mem-"):
                parts = body.split()
                if len(parts) >= 2:
                    mem = _mem_to_gb(parts[1])
    if cpus is None or mem is None:
        raise ResourceContractError("提交脚本缺少 #SBATCH --cpus-per-task 或 --mem：%s" % script_path)
    return cpus, mem


def preflight(root, expect_threads=None, expect_memory_gb=None, submit_script=None, environ=None):
    """用真正的 settings() 检查有效资源，并报告计划中的 Java 堆参数。"""
    environ = environ if environ is not None else os.environ
    sys.path.insert(0, os.path.join(str(root), "scripts"))
    from project import settings
    config = settings(root)
    resources = effective_compute_resources(config, environ=environ, require_allocation=True)
    if expect_threads is not None and resources.threads != int(expect_threads):
        raise ResourceContractError("预检线程 %s 不等于期望 %s" % (resources.threads, expect_threads))
    if expect_memory_gb is not None and resources.memory_gb != int(expect_memory_gb):
        raise ResourceContractError("预检内存 %sGiB 不等于期望 %sGiB" % (resources.memory_gb, expect_memory_gb))
    if submit_script:
        sbatch_cpus, sbatch_mem = parse_sbatch_resources(submit_script)
        if resources.threads != sbatch_cpus or resources.memory_gb != sbatch_mem:
            raise ResourceContractError(
                "settings 有效资源 %s/%sGiB 与提交脚本 #SBATCH %s/%sGiB 不一致"
                % (resources.threads, resources.memory_gb, sbatch_cpus, sbatch_mem)
            )
    lines = [
        "资源预检通过：来源=%s" % resources.source,
        "settings 有效线程=%s 内存=%sGiB" % (resources.threads, resources.memory_gb),
        "PAREsnip2 堆=%sGiB JAVA_TOOL_OPTIONS=%s" % (resources.heap_gb, resources.java_tool_options),
    ]
    if resources.slurm_cpus is not None or resources.slurm_memory_gb is not None:
        lines.append("Slurm 分配：CPU=%s 内存=%sGiB" % (resources.slurm_cpus, resources.slurm_memory_gb))
    return resources, lines


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("command", choices=("preflight", "heap", "overlay"))
    parser.add_argument("--root", default=os.environ.get("MIRNA_RUN_ROOT") or os.getcwd())
    parser.add_argument("--expect-threads", type=int)
    parser.add_argument("--expect-memory-gb", type=int)
    parser.add_argument("--submit-script")
    parser.add_argument("--memory-gb", type=int)
    args = parser.parse_args(argv)
    try:
        if args.command == "heap":
            if args.memory_gb is None:
                parser.error("heap 需要 --memory-gb")
            heap = paresnip2_heap_gb(args.memory_gb)
            print("heap_gb=%s JAVA_TOOL_OPTIONS=%s" % (heap, java_tool_options(heap)))
            return
        if args.command == "overlay":
            overlay = read_run_overlay()
            if overlay is None:
                print("no_overlay")
            else:
                print("threads=%s memory_gb=%s source=%s" % (overlay.threads, overlay.memory_gb, overlay.source))
            return
        resources, lines = preflight(
            args.root, args.expect_threads, args.expect_memory_gb, args.submit_script
        )
        for line in lines:
            print(line)
    except (ResourceContractError, ValueError, OSError, KeyError) as exc:
        print("资源契约失败：%s" % exc, file=sys.stderr)
        sys.exit(2)


if __name__ == "__main__":
    main()
