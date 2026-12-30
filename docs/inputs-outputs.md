# 01–12 输入、输出和交接条件

[新项目要填的文件](#新项目要填写的文件) · [按模块找结果](#按模块查找结果) · [作业索引](jobs.md) · [图件检查表](#图件检查表) · [跨模块对表](#跨模块如何对表) · [换批次验收](portability.md)

每一步都在所属模块中运行。下面两表的路径从相应模块目录起算，[跨模块对表](#跨模块如何对表)中的路径从项目根目录起算。切勿将不同运行的局部结果混用。

## 新项目要填写的文件

| 目录 | 从示例复制到 | 如何填写 |
|---|---|---|
| 01-02 | [samples.example.tsv](../01-02/samples.example.tsv) → `samples.tsv` | `sample group replicate fastq` 四列，制表符分隔。每个生物文库一行，组内重复号唯一。fastq 仅写文件名，可另加 `batch library_mode adapter_3p structure_source`。最后一列仅为已给出普通模式与接头的独立来源声明 |
| 01-02 | [library_profile.example.toml](../01-02/library_profile.example.toml) → `library_profile.toml` | `raw_dir` 指向原始单端 FASTQ.gz。未知结构与接头用 `auto`。按行声明的配置优先 |
| 03a | [reference.example.toml](../03a/reference.example.toml) → `reference.toml` | `genome` 填未压缩核基因组 FASTA。要完成注释比较和 09a，`[annotations]` 至少填一套同组装基因 GFF3。可选已核验的 Bowtie 1 索引 |
| 03a | `reference.toml` 顶层 `te`，可选 | 单独的重复序列与转座子区间 GFF。未压缩、九列、1-based 闭区间，染色体 ID 与组装一致，不混入基因 GFF3 |
| 03a | `reference.toml` 顶层 `repeat_families`，可选 | 另填家族共识 FASTA，须配套 `te`。例如 `>R1#LTR/Gypsy`，由 07d 用家族 ID 匹配 GFF。两个顶层字段都写在 `[annotations]` 前 |
| 03a | [main_reference.example.tsv](../03a/main_reference.example.tsv) → `main_reference.tsv` | 03a 比较后填写。`genes` 指向所选版本的 `genes.gff3`，`fasta_index` 指向同一组装的 `genome.fa.fai`。保留同目录的 `transcripts.fa` |
| 03b | [database.example.toml](../03b/database.example.toml) → `database.toml` | 版本与路径配套。miRBase 成熟体、前体和物种表，PmiREN 归档，Rfam 去重库和家族表，另需 4 个 Infernal 模型 |
| 03d | [focus.example.tsv](../03d/focus.example.tsv) → `focus.tsv`，可选 | 仅用于单独调查时的 `--focus`。保留 `name` 与 `sequence` 两列，不影响 04 提名或放行范围 |
| 04 | [resources.example.toml](../04/resources.example.toml) → `resources.toml` | 换成目标物种代码、miRador 源码根目录、四类 ncRNA 的 Bowtie 1 小索引前缀。`reference_subspecies` 缺省为空，`reference_sources` 缺省为 miRBase 与 PmiREN。示例物种必须按批次修改 |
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
| [03a 组装与基因结构](../03a/README.md) | 核基因组。注释比较需基因 GFF3，另可提供重复区间和配套家族库 | `01_genome/`（可包含 `TE.gff`、`repeat_families.fa`）、`02_compare/versions.tsv`、`02_compare/版本名/genes.gff3` 与同目录的 `transcripts.fa` | 基因、转录本、子特征的 ID/Parent 完整，染色体与链一致。记录主参考 |
| [03b 小 RNA 参考库](../03b/README.md) | 03a 组装、数据库与模型 | `miRNA/`、`rfam/`、`tRNA/`、`rRNA/`、`check/databases.tsv`、`check/shared.tsv` | 库的版本、来源、去重及跨类重叠可追溯 |
| [03c 序列来源](../03c/README.md) | PASS 文库、03a 索引和 03b 已核验的参考 | `counts/counts.tsv`、`counts/samples.tsv`、`annotation/sources.tsv.gz` 和 `annotation/summary.tsv` | 全序列逐库对账。多来源标签并存，不扣除命中 reads |
| [03d 跨类群诊断，可选](../03d/README.md) | PASS 文库、03b 完整 miRBase、03c 来源表。选做近似匹配还需 03a 和 03c 索引 | `counts/markers.tsv`、`comparison/rates.tsv`、`comparison/profiles.tsv` | 类群信号只作诊断。03d 不改变放行、候选或计数 |
| [04 四软件候选发现](../04/README.md) | 02、03a、工具资源。末步还需 03c | `inputs/samples.tsv`、`shortstack/<组合>/structure_check.tsv`、`predictions/all/calls.tsv`、`comparison/duplex.tsv`、`comparison/agreement.tsv`、`comparison/overlap.tsv`、`evidence/sequence_reads.tsv` | 核对 Y 簇与图件，失败保留原件。04 内部 07–09 完成后，全样本候选并集进入 05，交集仅用于统计 |
| [04 参考分支](../04/README.md#参考分支) | 03a/b/c、04 输入与物种、01–02 长度范围、06 环境 | `reference/` 下的 `scope.tsv`、`scope_records.tsv`、`models.tsv`、`outcomes.tsv`、`panel.tsv` | 核对同物种参考和亲本、方向、定位、推断臂及无模型原因 |
| [05 候选整合](../05/README.md) | 03a、04 两路来源及证据 | `05a/sources.tsv`、`05a/mirador_ids.tsv`、可选 `05a/reference.tsv`、`05a/reference_scope.tsv`、`05a/reference_scope_records.tsv`、`05b/duplex.tsv`、`05b/loci.tsv`、`05b/relations.tsv`、`05b/sequences.tsv`、`05c/hairpin.fa`、`05c/mature.fa`、`05c/id_map.tsv` | 双臂、位点、序列、评分窗口分开。检查未导出原因 |
| [06 加工证据](../06/README.md) | 03b 成熟体库与注释、04 逐库读段与带索引的 BAM、04 全样本文库表、05b–c | `06a/inputs/libraries.tsv`、`06a/mirscore/`、`06a/structure_check.tsv`、`06b/windows.tsv`、`06b/libraries.tsv`、`06b/genomic.tsv`、`06c/duplex.tsv`、`06c/homology.tsv`、`06c/boundaries.tsv`、`06c/te24.tsv` | 逐图核对前体、图例和标色。区分图件完整性、评分、逐库加工证据与定位支持 |
| [07 非冗余定量](../07/README.md) | 02 放行表、03c 全量计数、05 和 06 | `07a/sequence_evidence.tsv`、参考模式的 `07a/reference_scope.tsv`、`07b/counts_all.tsv`、`07b/rpm_all.tsv`、`07c/summary_all.tsv`、`07c/boundary.tsv`，兼容的 `07a/mirna_sequences.tsv`、`07a/mirna_loci.tsv`、`07b/counts.tsv`、`07c/summary.tsv`、`07c/report.html` | 每条完整序列仅计一次。总目录等于双臂目录加无双臂本物种成熟体，已知与预测可重叠 |
| [07d 重复家族](../07/README.md)，可选 | 03a 组装和可选重复参考、05b、06c、07a | `07d/reference.tsv`、`07d/families.tsv`、`07d/arms.tsv`、`07d/duplex.tsv`、`07d/report.html` | 分开统计全部重复和已分类 TE 覆盖。缺 GFF 记未评估。分级及整数矩阵不变 |
| [08 表达与敏感性](../08/README.md) | 07a 双臂目录、07b 的 `counts.tsv`、07c 的 `summary.tsv`，选用 07d 时还需其 `arms.tsv` 和 07a 的 `mirna_loci.tsv` | `08a/eligibility.tsv`、`08b/size_factors.tsv`、`08c/all.tsv`、`08d/all.tsv`、`08e/`、可选 `normalization/stability.tsv` | 主分析使用 S1，S2 单独拟合。需要 P1 时先做 08d 和两项 08f，再做 08g |
| [09 靶标预测](../09/README.md) | 03a 主参考、07a、08a、08c、可用稳定性和 09 内单独构建的两个程序 | `09a/mature.fa`、`09a/transcripts.fa`、`09c/sites.tsv`、`09c/pairs.tsv`、`09c/shared.tsv`、`09d/guides_by_contrast.tsv`、`09d/pairs_by_contrast.tsv` | 查询包括检出的 S1 和 S2，按精确切点合票。没有降解组可在此交付 |
| [10 降解组](../10/README.md) | 单端 PARE 文库、09a 全查询及转录本、09c 位点 | `10a/文库名/summary.tsv`、`10d/文库名/mapping.tsv`、`10e/summary.tsv`、`10e/degradome_evidence.tsv`、`10e/cleavage_sites.tsv`、`10e/cleavage_candidates.tsv` | 10c 要求查询全在 19–24 nt。每库独立，唯一标签、加权读数和候选共享分开 |
| [11 富集与网络](../11/README.md) | 同版功能注释、08a 样本与比较、09a/c/d、10 文库登记与 10e | `11a/coverage.tsv`、`11b/sets.tsv`、`11b/enrichment_results.tsv`、`11c/validation_priority.tsv`、`11c/nodes.tsv`、`11c/edges.tsv` | 前景属于有效背景。只用本比较对应组的切割证据。mRNA 缺失保留未评估 |
| [12 结果与报告](../12/README.md) | 06–11 正式表、10d 峰数据。01–02 放行表和 08e 图可选 | `12a/primary_pairs.tsv`、`12a/validation_priority.tsv`、`12a/observed_sites.tsv`、`12a/term_drivers.tsv`、`report.html` | 核对比较、关系、切割键和基因四类统计单位，报告只在本地打开 |

## 07 两套矩阵的用途

| 同一范围内必须配套 | 行的含义 | 下游 |
|---|---|---|
| `07a/sequence_evidence.tsv`、`07b/counts_all.tsv`、`07b/rpm_all.tsv`、`07c/summary_all.tsv` | 每条完整序列一行，含参考分支中可测但没有关联双臂的成熟体。该类序列等级记 NA，读数可以大于零 | 07c 展示与完整目录交付 |
| `07a/mirna_sequences.tsv`、`07b/counts.tsv`、`07b/rpm.tsv`、`07c/summary.tsv` | 仅有双臂关联的 S1、S2、S3。与总目录同 ID 的计数逐格相同 | 08a 读取序列表、整数和汇总，09a 还需要 08a 的检验资格。12a 沿用双臂目录 |

`07a/mirna_loci.tsv` 的每行是一套双臂中的一条臂，不能按记录条数放大丰度。分组以 PASS 文库为准。RPM 的分母是对应文库全部 Clean reads。缺少可用模型与本批未检出是两种不同情况。

## 图件检查表

[核验示意图](structure.svg) 中的 04 按簇检查，06 按评分窗口和图种检查。两者均保留原图，程序会在读取证据前重新核图。路径从项目根目录算起。

| 检查表 | 成功完成时的记录范围 | 异常时先查 |
|---|---|---|
| [04](../04/README.md#并发出图与独立复查) `04/shortstack/<组合>/structure_check.tsv` | 每个 `MIRNA=Y` 簇一行，按 `locus` 和 `location` 回查。确定没有 Y 簇且无多余图件时只有表头 | 该组合的预测表、GFF3、前体 FASTA 和 `run/strucVis/` |
| [06](../06/README.md#结构图与覆盖图核验) `06/06a/structure_check.tsv` | `05/05c/id_map.tsv` 每个 `mirscore_id` 对应 `RNAplots` 与 `strucVis` 各一行。`score` 是官方评分，`status` 是图件状态 | `reason`、`file`、最终评分 CSV 与原图。`file` 从本次评分的 `mirscore/` 起算 |
| 可选反向对照 `06/optional/order/structure_check.tsv` | 同样的窗口集合与图种。保留该次的评分、臂序及图件 | 只在反向目录回查，不从主顺序复制图件 |

有结构的评分 Fail 窗口也应出图。明确无效结构、官方 Fail 且缺少计数时，两行均标 `NOT_DRAWN`。未登记文件会产生额外错误行。核验出现 `FAIL`，或输入损坏导致无法建表时，该步停止。缺少报告时先看退出码和日志，不按零异常处理。

## 跨模块如何对表

下表列出核验所需的关键字段。路径从项目根目录算起，输入文件保留全部原列。列名区分大小写。

| 交接 | 对照字段或对象 | 应满足的关系 |
|---|---|---|
| 02c → 03c、03d、04 | `01-02/samples.tsv` 与 `release.tsv` 按 `sample` 核对 `group`、`replicate`，另读 `status`、`clean`、`clean_fastq` | 仅 PASS 有可交付文件。样本集合一致，每库记录数等于 clean，按样本名对照 |
| 03a → 09a | `03a/main_reference.tsv` 的 `resource`、`version`、`path_from_03a` | 核对选定基因 GFF3、同目录完整转录本与同一组装的 FASTA 索引。不得用 CDS 代替转录本 |
| 03c → 04、07 | `sample`、完整序列、每库原始计数 | `sources.tsv.gz` 供 04 关联证据。07 取 `counts.tsv` 的逐库计数。核、非编码 RNA、重复区间等来源标签可重叠，不能相加求总量 |
| 04 参考 → 05a | `taxon`、`source`、`role`、`accession`、`parent`、`model_id` | 按完整学名和库内编号核对亲本。范围外或有模糊碱基的成熟体在展开亲本前只记录一次去向。数据库来源不增加软件票数 |
| 04 → 05 | 四软件 `04/comparison/duplex.tsv` 的 `all` 非空行及启用的 `04/reference/models.tsv` | 同一染色体、链、双臂边界与序列只计一对。精确并集与 `05/05b/duplex.tsv` 对应。纯参考行的支持软件数为零 |
| 05 → 06 | `05/05c/id_map.tsv` 里的 `mirscore_id`、`duplex_id`、`locus_id`。05b 的 `relations.tsv`、`loci.tsv` | 逐窗口回查双臂和位点，允许一对多窗口。核对 `within_1nt` 的四端位移、直接关系和冲突分组。未导出原因见 `05/05c/not_exported.tsv` |
| 06c → 07a | `duplex.tsv` 中的 `candidate_ids`、`replicated_ids`、`preferred` 及数量字段 | 用本版 06c 生成。按 D 核对通过、精确复现及未评分数。07a 在 `mirna_loci.tsv` 保留逐臂裁决，序列矩阵不展开重复来源 |
| 06 → 07 → 08 | `sequence_id`、`sequence`、`sequence_grade`、`clean_total` | 07a 双臂序列表与 07b 的 `counts.tsv` 一一对应，行和等于 `clean_total`。列序对齐 07c 的 `sample`，分层列和及放行样本的组别一致。跨运行用完整序列和文库名对齐 |
| 07a、08a → 09a | `sequence_id`、`sequence`、`sequence_grade`、`detection`、`clean_total` | 两表序列集合及属性一致。查询范围为已检出的 S1 与 S2，保留低表达序列 |
| 08 → 09d | `sequence_id`、`comparison`、`numerator`、`denominator` | 方向一致。核对 08a 比较全集及各层 BH 分母。仅有表达记录的查询才有相应检验值。未检验保留原因，不能补零 |
| 09c → 10 | `sequence_id`、`transcript_id`、`anchor`、`genomic_bond` | 先按成熟体、转录本、精确切点合票。跨转录本用同一组装的染色体、链和切割键两侧坐标。相邻 1 nt 单列 |
| 08a、10 → 11 | `samples.tsv`、`contrasts.tsv`、10 的 `libraries.tsv` 与 10e 各库汇总 | 逐库核对名称、组、接头及建库字段，允许部分组没有降解库。登记后缺库、组名错误、切割键或竞争候选缺行时停止 |
| 09d → 11b、11c | `guides_by_contrast.tsv` 与 `pairs_by_contrast.tsv` 的 `comparison`、`sequence_id` | 前表保留零命中的查询，后表只含预测关系。每个比较中，按查询核对 T1、T2、T3 关系数 |
| 10e → 11 | `library`、`group`、`genomic_bond`、`U`、`W_allocated` | 每库每键核算一次。多个候选共享证据时不累加峰高。保留所有候选解释，按比较对应组取证 |
| 11 → 12 | `comparison`、`sequence_id`、`gene_id`、`priority` | 逐比较核定等级。`12/12a/primary_pairs.tsv` 跨比较取 `best_priority`，按 `best_comparison` 回查。富集以前景和背景中的去重基因为单位 |

已完成检验的零命中、缺少适用证据和任务失败分别处理。例子见[新批次验收](portability.md)。输入缺失、ID 冲突或统计对账未通过时，保留目录与日志，修正输入后换独立目录重做受影响的步骤。

[技术路线](route.md) · [Pixi 环境](pixi.md) · [返回首页](../README.md)
