# 11　靶基因功能、优先级与网络

[作业与资源](../docs/jobs.md#11-功能与网络) · [输入输出清单](../docs/inputs-outputs.md) · [Pixi 配置](pixi.toml) · [版本锁定](pixi.lock)

| 开始和交付 | 在 `11/` 目录操作 |
|---|---|
| 初次安装 | `pixi install --locked` |
| 输入 | 需要同版基因与条目映射、08a 组别与方向、09 的目标关系和 10e 逐库证据。可选 mRNA 证据须与材料和设计匹配。 |
| 验收 | 核对 `11b/sets.tsv` 的背景和前景，以及 `11c/validation_priority.tsv` 的比较、序列和基因。无适用库记 NA，已评估无支持记 E0。将各比较明细一并交付 12。 |

依赖 Python 3.12 和 SciPy。用 `pixi run --as-is python -B -m unittest -v` 检查跨组、跨等级误配和超几何检验的校正分母。

## 输入与运行

读取 `08/08a/{samples,contrasts}.tsv`、09a 的序列和转录本、09c 的关系与位点、09d 的表达关联表、`10/libraries.tsv` 和 10e 的逐库证据。功能映射由项目提供，填写的代表转录本必须属于 09a 中的相应基因，无代表转录本时将该字段留空。跨版本迁移须另行核对物种、组装版本、相关 CDS 与注释，ID 检查不能替代该步骤。

**何时可开始**　09a 的 `transcripts.tsv` 和 09c 的 `pairs.tsv` 就绪后，可先准备 11a。首次在 `11/` 下运行 `mkdir source` 并填入下列两份必需的 TSV。若目录已存在，先确认来源和版本。11b 等待 11a、09d 和 10e 完成，11c 还要读取 `11b/associations.tsv`。

- 按 [genes 示例](examples/genes.tsv) 整理 `source/genes.tsv`。每个可兼容的基因一行，保留代表转录本和可用的 symbol、KO、PFAM。
- 按 [terms 示例](examples/terms.tsv) 整理 `source/terms.tsv`。每行含 family、term_id、gene_id、term_name。family 取 GO_BP、GO_MF、GO_CC 或 KEGG。相同功能与基因只统计一次。示例仅说明列名。
- 可选 [matched_mrna 示例](examples/matched_mrna.tsv) 只在同材料、处理、时间及设计可比且证据来源明确时才填写为 `matched_mrna.tsv`。比较方向和组名须与 08 相同，基因 ID 须来自 09a。每个比较每基因一行，call 为 UP、DOWN、NS 或 NA。可覆盖部分关系。未提供文件、未覆盖或 NA 记为 NOT_ASSESSED。文件为空、断链、记录重复、方向错误或来源缺失时停止。不以靶基因的表达方向改变优先级。

| 独立提交 | 核查输出 |
|---|---|
| `sbatch 11a.slurm` | 11a/target_annotation.tsv、coverage.tsv。所有预测基因都保留，区分无兼容参考和无功能条目 |
| `sbatch 11b.slurm` | 11b/associations.tsv、sets.tsv、summary.tsv、enrichment_results.tsv。先看有效背景、前景和缺失 |
| `sbatch 11c.slurm` | 11c/validation_priority.tsv、S1_primary.tsv、S2_supplement.tsv、regulatory_network.tsv、nodes.tsv、edges.tsv |

上一项成功后独立提交下一项。已有输出目录会停止。

11b、11c 都检查 08a 比较 × 09a 查询的完整性、09c 的序列与基因配对唯一性、09d 每级关系数和表达判定，并按 09d 原规则核对关系分层与富集背景。三款工具完整运行且均零命中时，关系表和网络表仅保留表头，比较与空背景状态仍可查。预期有关系但记录缺失时停止。切勿手工构造空表代替未运行的步骤。

降解库可只覆盖部分组。组名按 08a 全体样本核对，未参加当前比较的组不提供该比较的证据。一侧有库、未取得对应支持记 E0，双方均无库记 NA。库名、分组、建库信息、逐库记录数、查询序列、精确切割键或候选集合矛盾时停止。11c 排序前用同批 09d 和 10e 重建关联，按比较、成熟序列和基因对照 11b 全部字段。行序可变，稳定性、E0 与 NA、代表峰等任一字段不符时停止。

**交给 [12](../12/README.md)**　保留 11a–11c 的完整目录和汇总表。按 `comparison`、`sequence_id`、`gene_id` 核对 `11c/validation_priority.tsv`，跨比较汇总前不要只留最高等级。按比较、集合、方向和功能库回查 `11b/sets.tsv` 的前景与有效背景，基因数与网络边数分开报告。

## 判定

- 同一比较只用分子组或分母组的文库。切割记录必须匹配成熟序列、基因及相应预测层级。弱位点的峰不替强位点升级。代表记录在同一条证据内选取，优先考虑 E1、非共享、较优类别和较高 U。其他记录仍在 10e。
- P1 依赖 [08 的稳定性核查](../08/08f.md) 在 09d 之前完成。P1 要求差异 S1/T1、E1、当前候选集合中只有一个解释，并在 08 中通过 Clean 总量和全部已定义的稳定性情景。未提供稳定性结果时不能升至 P1。P2 为其余有 E1/E2 的差异 S1/T1。P3 为缺明确切割支持的差异 S1/T1。P4 包含 S2 及其他非主分析层级。未达表达门槛的候选留在关联表。
- 网络以切割键连接候选和基因。DE_with_site_support 表示同一比较内有定位支持，possible_competitor 表示其他兼容序列。导入 Cytoscape 可用 nodes 和 edges 的 id、source、target。每条边是关系，不能累加峰计数。
- MAIN 用本比较可评价的 S1/T1 靶基因做背景，差异 S1/T1 的基因为前景，逐库别取有该功能注释的交集。按 miRNA 上调、下调、合并分别分析。每个比较、集合、方向和功能库单独做超几何上尾检验与 BH，背景中至少 3 个基因的条目全部入分母，包含零命中。空前景、空背景、饱和及无合格条目单列。
- CLEAN_ROBUST 仅保留更换总量参照后仍同向过门槛的前景。CLEAVAGE 与 UNSHARED 分别限制背景和前景到可归属的切割支持或存在非共享 T1 的关系。S2、S1_S2 和 S2_MINUS_TOP 检查补充集及靶标最多的一条 S2 对结果的影响。各组检验结果有关联，不能合并解释为一次全局 FDR。相关 miRNA、同源靶标和注释覆盖影响富集解释。

[返回总览](../README.md) · [输入与输出](../docs/inputs-outputs.md) · [Pixi 环境](../docs/pixi.md)
