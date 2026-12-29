# 12　最终表格和离线报告

在 12 目录运行 `pixi install --locked`。使用 Python 标准库。依赖同版 06c、07a–07c、08c、09a、09c、09d、10d、10e、11a–11c 的结果和 09 的 tables.py。若提供 01–02 的 release.tsv 和 08e 的图件，报告会一并嵌入。

| 单独提交 | 目的与输出 |
|---|---|
| `sbatch 12a.slurm` | 生成 12a/ 下的正式结果表。检查 primary_pairs.tsv、observed_sites.tsv、term_drivers.tsv |
| `sbatch 12b.slurm` | 12a 核查后生成自包含的 report.html。浏览器本地打开即可筛选、定位切割峰和导出 TSV 或 SVG |

输出已存在会停止。报告不需要历史名单。`report.html` 内嵌本次研究数据，按本地结果管理，公开分享前应另做脱敏。用 `pixi run --as-is python -B -m unittest -v` 可检查去重、空结果与防覆盖。

**保留上游输入**　12b 除了读取 `12a/`，还会回读同批 06–11 的汇总和 [10d](../10/README.md) 的逐库峰数据。生成网页后才可脱离运行目录浏览。网页和正式表都包含项目结果，须与通用源码分开存放。

## 交付前核对

1. 从 `12a/primary_pairs.tsv` 的 `best_priority` 和 `best_comparison` 出发，回查 `12a/validation_priority.tsv` 的同一比较、序列和基因。跨比较汇总没有保留每个方向的全部细节。
2. 对有切割证据的关系，先在 `12a/observed_sites.tsv` 按 `genomic_bond` 查看 `U_by_library`，再到 `12a/cleavage_sites.tsv` 核对各库原始支持。共享同一峰的多条关系只贡献一次该峰的读数。区分已评估未检出 E0 与无适用文库 NA。
3. 从 `12a/enrichment_results.tsv` 找到对应比较、方向和功能条目，在 `12a/term_drivers.tsv` 查驱动基因。保留背景和校正范围。
4. 仅在本地打开 `report.html`。交付完整研究结果时同时保留 `12a/` 正式表。公开源码时排除报告、分析表、运行日志和实际配置。

## 统计单位

- miRNA_catalog 和 miRNA_counts 按完整成熟序列计数。miRNA_DE 的方向是前组相对于后组。一个成熟序列对应多个基因时，表达检验只有一份。
- target_predictions 与 target_annotation 保存预测和功能。validation_priority 一行对应比较、成熟序列和基因。primary_pairs 仅收录差异 S1/T1，跨比较取最高等级一次，保留各比较原等级。若某一比较达标，其他比较仍须按自身证据解释。
- 同等级的代表比较依次按 E1、E2、E3、E0、NA 选取，再按比较名排序。E0 表示至少一组有适用文库但缺乏相应证据，NA 表示双方均无适用文库。逐比较表中 `evaluated_groups` 给出实际覆盖的组，`all_scales` 为空表示该优先候选未完成稳定性评估。比例分母为零时网页显示“—”。
- degradome_evidence 为逐库逐转录本软件记录。cleavage_sites 为逐库切割键，cleavage_candidates 为切割键对应的 miRNA 候选。observed_sites 跨库去重且保留每个库的 U。峰图沿转录本正向显示，按库独立标尺。
- regulatory_network 按比较、基因与切割键组织。enrichment_results 为所有可检验条目。term_drivers 列主分析显著条目的实际贡献序列、基因数及其他集合的校正 P。空白表示该集合未检验此项。
- 优先级供实验排序。无峰无法排除其他方式的调控。有峰也不能单独确定因果、靶标表达方向、组间切割强弱或组织中绝对丰度。

[返回总览](../README.md) · [输入与输出](../docs/inputs-outputs.md) · [Pixi 环境](../docs/pixi.md)
