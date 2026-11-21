#!/usr/bin/env python3
"""02 之前的建库配置检查（v2.2.0）：以 01b 的 library_structure.json 为准，核对旧配置是否冲突。

- config.yaml 结构与取值、MIRNA_TRIM_MODE 统一由 pipeline_config / library_structure 校验；
- 缺少 library_structure.json：停止，提示先运行 01b；
- MIRNA_UMI_MODE（v2.1.x 旧项）可留空；若写 none 而 01b 判定为 UMI 类，停止，不静默选一个；
- samples.tsv 的 umi 列与 01b 结论不一致：只警告（01b 证据优先）；
- MIRNA_TRIM_MODE=explicit 时 adapter_3p 必须为 ≥8 nt 的 ACGTN 序列，不回退 --small_rna。
"""
import sys

import library_structure as ls
import pipeline_config
from project import load_samples, settings

NO_UMI = ("none", "no", "false", "0")
UNKNOWN = ("unknown", "")


def main():
    pipeline_config.load_checked()
    config = settings()
    mode = ls.trim_mode(config)
    samples = load_samples()
    lib = ls.load(rows=samples)
    kind, status = lib["library_structure"], lib["decision"]["status"]
    umi_mode = (config.get("MIRNA_UMI_MODE") or "").strip()
    if umi_mode and umi_mode != "none":
        raise ValueError(f"MIRNA_UMI_MODE={umi_mode!r} 已弃用；UMI 由 01b 判定，"
                         "请删除该项或在 config.yaml 手动设 library_structure")
    if umi_mode == "none" and kind in ls.UMI_TYPES:
        raise ValueError(f"project.env 写了 MIRNA_UMI_MODE=none，但 01b 判定为 {kind}（{status}）。"
                         "请核对 01b 证据后删除 MIRNA_UMI_MODE，或在 config.yaml 手动设 library_structure: plain")
    for row in samples:
        declared = row["umi"].strip().lower()
        declared_umi = None if declared in UNKNOWN else declared not in NO_UMI
        if declared_umi is not None and declared_umi != (kind in ls.UMI_TYPES):
            print(f"警告：样本 {row['sample']} 在 samples.tsv 声明 umi={row['umi']}，但 01b 判定为 {kind}；以 01b 为准",
                  file=sys.stderr)
        if mode == "explicit" and not ls.valid_adapter(row.get("adapter_3p")):
            raise ValueError(f"样本 {row['sample']} 的 adapter_3p 无效（{row.get('adapter_3p')!r}）；"
                             "MIRNA_TRIM_MODE=explicit 时必须为 ≥8 nt 的 ACGTN 序列，且不会回退 --small_rna")
    print(f"建库参数：{len(samples)} 个样本；01b 建库结构 {kind}（{status}）；接头模式 {mode}")


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError) as error:
        sys.exit(f"建库配置错误：{error}")
