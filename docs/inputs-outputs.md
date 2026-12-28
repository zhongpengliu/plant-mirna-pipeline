# 01–12 输入、输出和交接条件

换批次先看[新项目接入与验收](portability.md)。11b 和 11c 需同时保留 09d 的 `guides_by_contrast.tsv` 与 `pairs_by_contrast.tsv`，前者包含所有查询，后者只含实际预测关系。

**表中路径以所在模块为起点。** 每个步骤在自身目录运行，跨模块读取同一项目的兄弟目录。模块名链接到单步命令和详细参数。按需选用模块，切勿将两次运行的局部结果混用。

## 新项目要填写的文件

| 目录 | 从示例复制到 | 如何填写 |
|---|---|---|
| 01-02 | [samples.example.tsv](../01-02/samples.example.tsv) → `samples.tsv` | `sample group replicate fastq` 四列，制表符分隔。每个生物文库一行，组内重复号唯一。fastq 仅写文件名，可另加 `batch library_mode adapter_3p structure_source`。最后一列仅为已给出普通模式与接头的独立来源声明 |
| 01-02 | [library_profile.example.toml](../01-02/library_profile.example.toml) → `library_profile.toml` | `raw_dir` 指向原始单端 FASTQ.gz。未知结构与接头用 `auto`。按行声明的配置优先 |
| 03a | [reference.example.toml](../03a/reference.example.toml) → `reference.toml` | `genome` 填未压缩核基因组 FASTA，`[annotations]` 填至少一套同组装基因 GFF3。可选已核验的 Bowtie 1 索引 |
| 03a | `reference.toml` 顶层 `te`，可选 | 单独的重复序列与转座子区间 GFF。未压缩、九列、1-based 闭区间，染色体 ID 与组装一致，不混入基因 GFF3 |
| 03a | `reference.toml` 顶层 `repeat_families`，可选 | 另填家族共识 FASTA，须配套 `te`。例如 `>R1#LTR/Gypsy`，由 07d 用家族 ID 匹配 GFF。两个顶层字段都写在 `[annotations]` 前 |
| 03a | [main_reference.example.tsv](../03a/main_reference.example.tsv) → `main_reference.tsv` | 03a 比较后填写。`genes` 指向所选版本的 `genes.gff3`，`fasta_index` 指向同一组装的 `genome.fa.fai`。保留同目录的 `transcripts.fa` |
| 03b | [database.example.toml](../03b/database.example.toml) → `database.toml` | 版本与路径配套。miRBase 成熟体、前体和物种表，PmiREN 归档，Rfam 去重库和家族表，另需 4 个 Infernal 模型 |
| 04 | [resources.example.toml](../04/resources.example.toml) → `resources.toml` | 换成目标物种代码、miRador 源码根目录、四类 ncRNA 的 Bowtie 1 小索引前缀。示例代码不代表默认物种 |
| 08 | [contrasts.example.tsv](../08/contrasts.example.tsv) → `contrasts.tsv`，可选 | `numerator denominator` 两列。正值表示前组更高。省略时按矩阵中组的出现顺序两两比较 |
| 08 | `reference_sets.tsv`，评估 P1 时生成 | 用 [08f 说明](../08/08f.md) 中的 `reference_sets.R` 生成，基础扫描覆盖单序列和多成员家族。额外方案预先登记 |
| 10 | [libraries.example.tsv](../10/libraries.example.tsv) → `libraries.tsv` | `library group fastq adapter structure umi`。真实组名要与 08 相同。降解组接头单独核实，已剪切时用 `REMOVED` |
| 10 | [workbench.example.txt](../10/workbench.example.txt) → `workbench.txt` | 单行填写包含 `ServerWorkbench.jar`、`data`、`ExeFiles` 的目录 |
| 11 | [genes.tsv](../11/examples/genes.tsv)、[terms.tsv](../11/examples/terms.tsv) → `source/` | 按同版基因 ID 提供代表转录本和功能映射。可另备 [matched_mrna.tsv](../11/examples/matched_mrna.tsv)，放在 `11/` 目录 |

示例行用于说明格式。请全部替换为自己的输入，使用 UTF-8，保留表头、大小写和空字段。从 01 运行到 12 时，样本名以字母或数字开头，其余只用英文字母、数字、下划线和短横线，避开 `all`、`legacy`、`sequence` 等内部列名。项目路径不要含空格或逗号。组名建议只用英文字母、数字、下划线和短横线，不含空白。不同 Run、Lane 的同一份文库不能增加生物学重复数。

## 按模块查找结果

| 模块 | 必要输入 | 主要输出 | 交接前核对 |
|---|---|---|---|
| [01 原始质控与接头](../01-02/README.md) | 样本表、配置、四行式 Phred+33 FASTQ.gz | `01a_raw_qc/raw_qc_summary.tsv`、`01b_prediction/predictions.tsv`、`01b_decision/decisions.tsv`、`01b_validation/adapters.tsv` | A 提名，B 锁定切点，C 独立复核。两集的 `metrics.tsv` 分列读段、参考与留出证据。可选结构声明见 [01b](../01-02/判定标准.md)。`probe_only` 不进 02 |
| [02 清洗与放行](../01-02/README.md) | 01a、01b 与原始文件 | `02a_clean/cleaning.tsv`、`02b_clean_qc/qc_summary.tsv`、`02c_retention/summary.tsv`、`release.tsv`、`Cleandata/` | raw 等于各互斥损失与 clean 之和。下游仅读 PASS 行的 `clean_fastq` |
| [03a 组装与基因结构](../03a/README.md) | 核基因组、基因 GFF3，另可提供重复区间和配套家族库 | `01_genome/`（可包含 `TE.gff`、`repeat_families.fa`）、`02_compare/versions.tsv`、各版本 GFF3 与全转录本 FASTA | 基因、转录本、子特征的 ID/Parent 完整，染色体与链一致。记录主参考 |
| [03b 小 RNA 参考库](../03b/README.md) | 03a 组装、数据库与模型 | `miRNA/`、`rfam/`、`tRNA/`、`rRNA/`、`check/databases.tsv`、`check/shared.tsv` | 库的版本、来源、去重及跨类重叠可追溯 |
| [03c 序列来源](../03c/README.md) | PASS 文库、03a 索引和 03b 参考 | `counts/counts.tsv`、`counts/samples.tsv`、`annotation/sources.tsv.gz` 和 `summary.tsv` | 全序列逐库对账。多来源标签并存，不扣除命中 reads |
| [03d 跨类群诊断，可选](../03d/README.md) | PASS 文库、03b 完整 miRBase、03c | `counts/markers.tsv`、`comparison/rates.tsv`、`profiles.tsv` | 类群信号只作诊断。03d 不改变放行、候选或计数 |
| [04 四软件候选发现](../04/README.md) | 02、03a、工具资源。末步还需 03c | `inputs/samples.tsv`、`predictions/all/calls.tsv`、`comparison/duplex.tsv`、`agreement.tsv`、`overlap.tsv`、`evidence/sequence_reads.tsv` | 保留原生结果。内部 07–09 完成后，全样本候选并集进入 05，交集仅用于统计 |
| [05 候选整合](../05/README.md) | 03a、04 原生输出及证据 | `05a/sources.tsv`、`05b/duplex.tsv`、`loci.tsv`、`sequences.tsv`、`05c/hairpin.fa`、`mature.fa`、`id_map.tsv` | 双臂、位点、序列、评分窗口分开。检查未导出原因 |
| [06 加工证据](../06/README.md) | 03a、03b、04 文库与候选、05b–c | `06a/mirscore/`、`06b/libraries.tsv`、`genomic.tsv`、`06c/duplex.tsv`、`boundaries.tsv`、`te24.tsv` | 区分官方评分、逐库加工证据与定位支持。核对长产物及边界冲突 |
| [07 非冗余定量](../07/README.md) | 02 放行表、03c 全量计数、05 和 06 | `07a/mirna_sequences.tsv`、`mirna_loci.tsv`、`07b/counts.tsv`、`07c/summary.tsv`、`report.html` | 每条完整序列仅计一次。S1 + S2 + S3 + 其他等于该库 Clean |
| [07d 重复家族](../07/README.md)，可选 | 03a 组装和可选重复参考、05b、06c、07a | `07d/reference.tsv`、`07d/families.tsv`、`07d/arms.tsv`、`07d/duplex.tsv`、`07d/report.html` | 分开统计全部重复和已分类 TE 覆盖。缺 GFF 记未评估。分级及整数矩阵不变 |
| [08 表达与敏感性](../08/README.md) | 07 序列、整数矩阵与样本表 | `08a/eligibility.tsv`、`08b/size_factors.tsv`、`08c/all.tsv`、`08d/all.tsv`、`08e/`、可选 `normalization/stability.tsv` | 主分析使用 S1，S2 单独拟合。需要 P1 时先做 08d 和两项 08f，再做 08g |
| [09 靶标预测](../09/README.md) | 03a 主参考、07a、08a、08c 和可用稳定性 | `09a/` 查询和转录本、`09c/sites.tsv`、`pairs.tsv`、`shared.tsv`、`09d/pairs_by_contrast.tsv` | 查询包括检出的 S1 和 S2，按精确切点合票。没有降解组可在此交付 |
| [10 降解组](../10/README.md) | 单端 PARE 文库、09a 全查询及转录本、09c 位点 | `10d/文库名/mapping.tsv`、`10e/degradome_evidence.tsv`、`cleavage_sites.tsv`、`cleavage_candidates.tsv` | 10c 要求查询全在 19–24 nt。每库独立，唯一标签、加权读数和候选共享分开 |
| [11 富集与网络](../11/README.md) | 同版功能注释、09a/c/d、10e | `11a/coverage.tsv`、`11b/enrichment_results.tsv`、`11c/validation_priority.tsv`、`nodes.tsv`、`edges.tsv` | 前景属于有效背景。只用本比较对应组的切割证据。mRNA 缺失保留未评估 |
| [12 结果与报告](../12/README.md) | 06–11 正式表、10d 峰数据。01–02 放行表和 08e 图可选 | `12a/primary_pairs.tsv`、`observed_sites.tsv`、`term_drivers.tsv`、`report.html` | 核对比较、关系、切割键和基因四类统计单位，报告只在本地打开 |

## 最容易混淆的连接键

- **表达**按完整序列分配 `sequence_id`。跨批次用序列本身核对。多个前体共用一行整数计数，不能把位点表按行相加。
- **预测**先按同一成熟序列、转录本、精确切点合票。跨转录本使用同一组装的染色体、链和切割键两侧坐标。相邻 1 nt 单列。
- **降解**按文库和基因组切割键核算。多个候选可以共享一份证据，不能重复计算峰高，也不能据此指定唯一调控者。
- **优先级**先按比较、序列、基因确定。`12a/primary_pairs.tsv` 跨比较取最高等级，回看 `validation_priority.tsv` 才能确定具体比较和方向。富集统计的是去重基因数。

[技术路线](route.md) · [Pixi 环境](pixi.md) · [返回首页](../README.md)
