# 12　最终表格和离线报告

[作业与资源](../docs/jobs.md#12-正式表与离线报告) · [输入输出清单](../docs/inputs-outputs.md) · [Pixi 配置](pixi.toml) · [版本锁定](pixi.lock)

| 开始和交付 | 在 `12/` 目录操作 |
|---|---|
| 初次安装 | `pixi install --locked` |
| 输入 | 准备同批 06–11 的正式表、10d 的标签与峰数据。若有 01–02 放行表或 08e 图件，应与当前文库一致。 |
| 验收 | 用 `12a/primary_pairs.tsv` 回查 `12a/validation_priority.tsv`。核对峰高、未评估状态和比较方向，再打开 `report.html`。表与页面含实际项目数据，单独私有保存。 |

使用 Python 标准库。依赖同版 06c、07a–07c、08c、09a、09c、09d、10d、10e、11a–11c 的结果和 09 的 tables.py。若提供 01–02 的 release.tsv 和 08e 的图件，报告会一并嵌入。

| 单独提交 | 目的与输出 |
|---|---|
| `sbatch 12a.slurm` | 生成 12a/ 下的正式结果表。检查 primary_pairs.tsv、observed_sites.tsv、term_drivers.tsv |
| `sbatch 12b.slurm` | 12a 核查后生成自包含的 report.html。浏览器本地打开即可筛选、定位切割峰和导出 TSV 或 SVG |

输出已存在会停止。报告不需要历史名单。`report.html` 内嵌本次研究数据，按本地结果管理，公开分享前应另做脱敏。用 `pixi run --as-is python -B -m unittest -v` 可检查去重、空结果与防覆盖。

**保留上游输入**　12a 对照 11c 逐比较汇总、优先级全表和 S1 主表，并按库和切割键核对证据行数。12b 还会回读同批 06–11 的汇总、[10d](../10/README.md) 各库长度表和 10e 峰图数据。若提供 01–02 放行表，PASS 样本、分组和清洗读数须与 07 一致。缺少对应峰或读数不符时停止。生成网页后才可脱离运行目录浏览。网页和正式表都包含项目结果，须与通用源码分开存放。

**总目录交付**　`12a/miRNA_catalog.tsv` 和 `miRNA_counts.tsv` 来自 07 的双臂目录。若要完整交付无可用双臂的参考成熟体，另附 `../07/07a/sequence_evidence.tsv` 和 `../07/07b/counts_all.tsv`，保留 NA 的原始含义。

## 独立运行对照

两套结果均完成后，可在本目录单独运行 `pixi run --as-is python -B compare_runs.py ../../baseline ../../candidate`。参数为两个项目根目录，逐表检查各步交接与最终结果，输出到标准输出。详见[状态说明](../docs/validation.md#两次完整运行的只读对照)和[证据边界](../docs/validation.md#判断一条调控关系)。

比较程序核对其 `REQUIRED` 和 `OPTIONAL` 中列出的表。还需按[扩展表核验](../docs/validation.md#扩展表核验)检查 04–07 新增的范围、总矩阵和边界名单。

## 交付前核对

1. 首页的“导出 P1 表”逐比较列出，同一序列和基因可出现多行。“优先关系”中的“导出去重名单”按序列和基因合并。若要核对两者，从 `12a/primary_pairs.tsv` 的 `best_priority` 和 `best_comparison` 出发，回查 `12a/validation_priority.tsv` 的同一比较、序列和基因。跨比较汇总没有保留每个方向的全部细节。
2. 对有切割证据的关系，先在 `12a/observed_sites.tsv` 按 `genomic_bond` 查看 `U_by_library`，再到 `12a/cleavage_sites.tsv` 核对各库原始支持。共享同一峰的多条关系只贡献一次该峰的读数。区分已评估未检出 E0 与无适用文库 NA。
3. 从 `12a/enrichment_results.tsv` 找到对应比较、方向和功能条目，在 `12a/term_drivers.tsv` 查驱动基因。保留背景和校正范围。
4. 仅在本地打开 `report.html`。交付完整研究结果时同时保留 `12a/` 正式表。公开源码时排除报告、分析表、运行日志和实际配置。

首页按组显示实际降解库数，另列 UMI 未知和结构未确认的文库数，两类可能重叠。未评估靶基因表达的分母为逐比较 P1 / P2 关系行数，不能与跨比较去重对数直接相除。未评估与已测但不显著应分别解释。

## 统计单位

- miRNA_catalog 和 miRNA_counts 按完整成熟序列计数。miRNA_DE 的方向是前组相对于后组。一个成熟序列对应多个基因时，表达检验只有一份。
- target_predictions 与 target_annotation 保存预测和功能。validation_priority 一行对应比较、成熟序列和基因。primary_pairs 仅收录差异 S1/T1，跨比较取最高等级一次，保留各比较原等级。若某一比较达标，其他比较仍须按自身证据解释。
- 同等级的代表比较依次按 E1、E2、E3、E0、NA 选取，再按比较名排序。E0 表示至少一组有适用文库但缺乏相应证据，NA 表示双方均无适用文库。逐比较表中 `evaluated_groups` 给出实际覆盖的组，`all_scales` 为空表示该优先候选未完成稳定性评估。比例分母为零时网页显示“—”。
- degradome_evidence 为逐库逐转录本软件记录。cleavage_sites 为逐库切割键，cleavage_candidates 为切割键对应的 miRNA 候选。observed_sites 跨库去重且保留每个库的 U。峰图沿转录本正向显示，按库独立标尺。
- regulatory_network 按比较、基因与切割键组织。enrichment_results 为所有可检验条目。term_drivers 列主分析显著条目的实际贡献序列、基因数及其他集合的校正 P。空白表示该集合未检验此项。
- 优先级供实验排序。无峰无法排除其他方式的调控。有峰也不能单独确定因果、靶标表达方向、组间切割强弱或组织中绝对丰度。

[返回总览](../README.md) · [输入与输出](../docs/inputs-outputs.md) · [Pixi 环境](../docs/pixi.md)
