# 03a · 参考基因组和基因结构注释

[作业与资源](../docs/jobs.md#03a-核组装和注释) · [输入输出清单](../docs/inputs-outputs.md) · [Pixi 配置](pixi.toml) · [版本锁定](pixi.lock)

| 开始和交付 | 在 `03a/` 目录操作 |
|---|---|
| 初次安装 | `pixi install --locked` |
| 输入 | 在 `reference.toml` 填写未压缩的核组装 FASTA，准备做靶标时再提供同版基因 GFF3。重复区间 GFF 与家族共识 FASTA 是独立的可选输入。 |
| 验收 | `01_genome/summary.tsv` 通过后，组装和索引可交 03b、03c、04。完成 `02_compare/` 并登记 `main_reference.tsv` 后，09a 才能取得选定的整套转录本。坐标或 ID 矛盾时停止。 |

常规流程只有两个独立作业。输出已存在时停止，请使用新的工作目录。大型数据始终在计算节点处理。

## 准备

**向下游交付两组文件。** 03b、03c、04 需要 `01_genome/` 下的组装和各自需要的索引。09a 还需要 `main_reference.tsv` 及其中选定的 `genes.gff3` 和同目录 `transcripts.fa`。只做 03–07 的常规分析时可先完成组装和索引。进入 09a 前，即使只有一套注释也要完成第二项核对并填写选择表。重复区间 GFF 和家族共识 FASTA 另按[可选参考组合](../docs/route.md#03a-的两份可选参考)登记。

- Linux x86-64，Pixi 和 Slurm。执行 `pixi install --locked`。两份 Slurm 文件头部列明资源申请，按集群选择分区。
- 从 [reference.example.toml](reference.example.toml) 复制为 `reference.toml`，填写一份原始基因组。执行 `02_compare.slurm` 时须有至少一份 GFF3。输入为未压缩的本地文件。旧项目的 TE、索引前缀、同组装 FASTA、已有剪接转录本及代表转录本表均可选。
- 在计算节点用 `pixi run --as-is python -B -m unittest -v` 验证小型数据。程序中的比较不依赖目标物种或样本数量。

## 1　组装和索引

单独提交 `sbatch 01_genome.slurm`。查看 `01_genome/summary.tsv` 和 `logs/genome.<作业号>.log`。

1. 以 FASTA 首个空白前的名称为 ID，逐条核对长度和碱基。允许大小写、换行和备选 FASTA 的排列顺序不同。重复 ID、非法碱基或组装不一致会停止。
2. 在新目录为所选物理 FASTA 建立 .fai。检查可选 TE 的九列格式、序列名和坐标范围。记录最长序列和后续 BAM 索引建议。
3. 指定旧 Bowtie 1 前缀时，使用六个配套索引文件的链接。检查名称、顺序、长度及 bowtie-inspect 还原碱基。仅在这一步把简并碱基按 N 比较。缺件或不符时停止。未提供前缀时以四线程新建索引。
4. 较大组装首次建索引可能需要增加内存和时间。这里核验参考序列，未执行真实 reads 比对。

### 可选的重复注释

在 `reference.toml` 的 `[annotations]` 之前设置。基因结构 GFF3 始终单独登记。重复注释须与核组装坐标一致，输入为未压缩文件。

| 配置键 | 01_genome 中的入口 | 约定 |
|---|---|---|
| `te` | `TE.gff` | 只含重复区间的九列 GFF，1-based 闭区间，不附带 FASTA。不能混入基因注释 |
| `repeat_families` | `repeat_families.fa` | 可选家族共识 FASTA，标题形如 `>R1#LTR/Gypsy`，家族 ID 要能与区间文件配对 |

03a 保留原文件链接并检查 GFF 列数、染色体名称和坐标范围。03c、05b 依据 `01_genome/summary.tsv` 的 `te_intervals` 区分可选参考。登记为 `NA` 且无 `TE.gff` 时标为未评估。登记了区间但文件丢失、为空或断链，或未登记却存在文件时停止。07d 再检查家族库、GFF 与 05–07 的配套关系。家族库不提供基因组位置，不能单独代替 GFF。仅有区间时仍可记录覆盖，有明确分类属性时可直接使用。

## 2　注释和序列

确认上一作业成功后，单独提交 `sbatch 02_compare.slurm`。仅一套 GFF3 时仍执行结构与序列核对，多套则做全部两两比较。保留每版的转录本 FASTA，主参考的完整转录本还供 09a 核对。

| 结果文件，均在 02_compare/ | 解释 |
|---|---|
| versions.tsv | 每版基因与转录本数量、外显子段数、CDS 质量及历史转录本差异。外显子按异构体累计。previous_only、current_only、previous_different 依次表示旧版独有、本版独有、同 ID 序列不同 |
| pairs.tsv | 每对版本先检查 ID 增删，再按共有 ID 统计差异。右版相对左版计算 shorter 和 longer。各差异列可重叠 |
| changes.tsv | 每条差异的基因、方向、外显子链、CDS 坐标和 phase。1-based 闭区间，按转录方向排列。translated_codons 仅减去最后一个终止符，遇到内部终止时不代表真实蛋白长度 |
| protein_issues.tsv | 标准核遗传密码下的 CDS 质量提示。最后一个终止以外的终止均计入 internal_stop。部分 CDS、非标准起始、翻译例外等需单独解释 |
| representatives.tsv、incompatible.tsv | 可选。固定蛋白注释实际使用的代表清单，按基因和转录本 ID、染色体、链、CDS 分段、phase、序列及翻译核对。兼容仅说明可对应到同一模型 |
| 各版本的 gffread.log | 独立提取工具的原始日志 |

## 3　如何确定主参考

优先使用与目标材料和组装相匹配、来源可追溯、外显子及剪接有可靠支持的注释。各版本转录本 ID、父基因、链、外显子和完整序列相同时，可维持已核验的主参考。若仅 CDS 有变化，单独记录 protein_issues 和代表蛋白兼容性。若转录本结构不同，需要额外剪接或全长证据，不能按终止数最少自动胜出。选定后在 `main_reference.tsv` 记录资源、版本、相对路径。主参考可直接使用 01_genome 下的 genome.fa、genome.fa.fai、可选 TE.gff、Bowtie 前缀 genome 和 02_compare 下对应版本的 genes.gff3。

在 `03a/` 执行 `cp -n main_reference.example.tsv main_reference.tsv`，将 `genes` 行的版本和路径改成实际选择。路径相对 03a。09a 使用 `genes` 与 `fasta_index`，并在所选 GFF3 同目录读取 `transcripts.fa`。若 `[annotations]` 的键改为 `release1`，路径为 `02_compare/release1/genes.gff3`。请保留 03a 生成的配套序列和软链接。

**交接检查**　在 [主参考表示例](main_reference.example.tsv) 中，`path_from_03a` 相对 `03a/` 解析。核对 `genes` 行的版本名与 `02_compare/` 下选定的目录，再按 `transcript_id` 对照同版拼接转录本。[09a](../09/README.md) 使用完整转录本预测，同一基因的不同转录本继续保留。不要用 CDS 或代表转录本替换整套 `transcripts.fa`。

## 适用范围

- 支持标准核基因组与有 gene → mRNA/transcript → exon/CDS 层级的 GFF3。一个转录本需对应一个明确的父基因。可处理多个转录本共享外显子。缺少 exon 时按可用 CDS 和显式 UTR 分段标记推断范围，不能据此声称末端完整。无法可靠解析、外显子重叠、CDS 越界或 gffread 与独立拼接不一致会停止。
- 按稳定 ID 比较，重命名会显示为新增或缺失。换 ID 需有明确对应表。涉及不同组装时先解决组装差异。不同核遗传密码、细胞器和特殊翻译例外不适用这里的标准翻译判定。
- 比较作业把参考和注释读入内存，申请量见脚本头部。超大物种或更多版本应相应调整。本步完成后停止。

[返回总览](../README.md) · [输入与输出](../docs/inputs-outputs.md) · [Pixi 环境](../docs/pixi.md)
