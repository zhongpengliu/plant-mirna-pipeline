# 03c · 序列来源注释

[作业与资源](../docs/jobs.md#03c-完整序列与来源) · [输入输出清单](../docs/inputs-outputs.md) · [Pixi 配置](pixi.toml) · [版本锁定](pixi.lock)

| 开始和交付 | 在 `03c/` 目录操作 |
|---|---|
| 初次安装 | `pixi install --locked` |
| 输入 | 需要 02c 全部 PASS 读段、03a 组装与索引、03b 清单和 RNA 库。计数与建库独立，两种比对分别汇总。 |
| 验收 | 按样本核对 `counts/samples.tsv`，把 `counts/counts.tsv` 留给 07b，把 `annotation/sources.tsv.gz` 和 `summary.tsv` 留给 04。原始总数或 ID 对不上时暂停。 |

每条不同的 Clean 序列占一行，末尾是样本的原始 reads 数。单次出现也保留。基因组位置、转录本参考及成熟体名称都可一对多。**匹配不增加计数，不覆盖其他证据，不触发过滤。**

## 运行前

在 Linux x86-64 的 03c 目录执行 `pixi install --locked`。以 `pixi run --as-is python -B -m unittest -v` 做小数据测试。计算节点须能访问下列文件。每行作业单独提交，核对成功后自行选择下一项。脚本不自动提交其他作业。输出目录已存在时停止，若要重跑请用新目录。

| 上游目录 | 读入内容 |
|---|---|
| ../01-02 | [原始样本表与放行表](../01-02/README.md) 列出的全部 PASS 文库、对应的 clean_fastq 和 library_profile.toml 的长度范围。要求四行式 Clean FASTQ，序列仅含 A/C/G/T，U 统一为 T。样本 ID 不能与下游表头或汇总名 ALL 重名 |
| ../03a/01_genome | 已核验的 genome.fa、.fai、Bowtie 1 前缀 genome 和 summary.tsv。TE.gff 可选，未提供时 TE 列为 NA，已登记却丢失时停止 |
| ../03b | check/databases.tsv、重叠表，miRNA、rfam、tRNA、rRNA 的主参考与注释。可选 cp_tRNA 和 cp_rRNA 应成对登记，版本须与叶绿体 FASTA 和位点表一致。清单缺失或矛盾时停止 |

## 常规作业

第 1 项完成后核对 `counts/samples.tsv` 的 `sample` 与 `clean` 是否对应 `../01-02/release.tsv` 的全部 PASS 文库。计数与建索引可独立提交。基因组比对依赖计数和 03a 索引，ncRNA 比对依赖计数和本模块参考索引。两路汇总齐备后才能进行来源注释。[04 的证据汇总](../04/README.md)读取 `annotation/sources.tsv.gz`，[07b](../07/README.md) 读取 `counts/counts.tsv` 和 `counts/samples.tsv`。保留同批样本列顺序与 ID 表。两路结果均来自全部放行文库，不能先扣除多来源序列再计数。

| 次序 | 在 03c 目录单独提交 | 查看结果 |
|---|---|---|
| 1 | `sbatch 01_counts.slurm` | counts/samples.tsv 逐样本总量及不同序列数。counts/counts.tsv 和 reads.fa 使用同一个数字 ID |
| 2 | `sbatch 02_index.slurm` | index/reference.*。03b 的 RNA 库及可选叶绿体全序列合并建索引。与计数相互独立 |
| 3a | `sbatch 03_map.slurm genome` | genome/bowtie.log 与 hits.tsv.gz |
| 3b | `sbatch 03_map.slurm ncrna` | ncrna/bowtie.log 与 hits.tsv.gz。和 3a 输入相同 |
| 4a | `sbatch positions.slurm` | positions/genome.tsv，逐 ID 统计核基因组匹配和 TE 重叠 |
| 4b | `sbatch families.slurm` | families/hits.tsv，同一 ID 和方向只保留一次相同的 Rfam 家族组合，本物种匹配逐位置保留 |
| 5 | `sbatch annotate.slurm` | annotation/summary.tsv、sources.tsv.gz 和 miRNA_matches.tsv。完成后停止 |

3a 依赖 1，3b 依赖 1 和 2。4a、4b 分别依赖 3a、3b。5 需要两边完成。Rfam 及大基因组可能产生数亿个位置，因此 4a、4b 用 Pixi 中的 C++ 编译器处理压缩文件的数据流。两份原始位置表均保留。Slurm 分区、时间和内存按实际集群调整，基因组 TE 标记约需每碱基 1 字节。计数内存与不同序列数及样本数的乘积相关。超大队列应先评估内存与存储。

## 判读

- `sources.tsv.gz` 为全量表，序列是跨批次比较的键，数字 ID 只在本批使用。末尾各样本列相加即原始计数。输出前核对样本总量、不同序列数、两个比对作业的处理条数、命中条数和位置总数。
- `mature_id`、`star_id` 为按测序方向与完整参考等长、全序列相同的编号。可到 03b/miRNA/annotation.tsv 查询物种和名称。`miRNA_matches.tsv` 收录上述任一列非空的子集。两列可同时命中。不能把异种同源记录视为本物种已表达的 miRNA 基因。
- 两次 [Bowtie 1](https://bowtie-bio.sourceforge.net/manual.shtml) 均用 `-f -v 0 -a`，查询序列须全长连续、零错配，搜索双链，保留全部命中。hits.tsv.gz 无表头，依次为数字 ID、方向、参考名、0-based 左端。闭区间为左端加 1 至左端加序列长度。
- `forward_sources`、`reverse_sources` 以注释转录方向为准，按 03b 口径保留 Rfam 类别和家族号、本物种 tRNA、rRNA 和叶绿体 RNA。仅反向匹配不能直接支持对应转录本产生了该片段。`forward_features`、`reverse_features` 标明本物种参考分型及参考上的 5p、3p 或 internal。CCA1、CCA2、CCA3 表示命中延伸到模型补入的 C、CC、CCA，splice 表示跨已注释拼接点。两类标记都不能单独证明加工方式。
- `cp_plus/minus` 是叶绿体全基因组的正反向命中数，按线性记录检索，不跨环的起始位置。与核组装都匹配时保留两个来源。无叶绿体参考时为 NA。`genome_plus/minus` 是核组装两条链的命中数。`genome_loci` 按位置计，回文序列同一位置的两个方向只计一次。
- `te_any_loci` 为至少覆盖一个 TE 注释碱基的位置数。`te_full_loci` 要求该位置全长都落在 TE 区间并集，均不限定 TE 方向。无法由 TE 重叠、多重比对或长度单独证明 siRNA 身份。
- `summary.tsv` 各标签分别统计不同序列数和 reads，比例以相应样本全部 Clean reads 为分母。ALL 的序列数取并集。各标签可重叠。nc_forward、nc_reverse 等只指转录本库，整条叶绿体基因组另列。no_exact_reference 表示本模块全部主参考均未精确匹配，仍保留。长度变体、末端加尾、未收录的序列、错配、组装差异等均可能造成未命中。此阶段没有预测前体或判定 miRNA、siRNA 的发生途径。

## 专项复核 03b 重叠表

有重叠记录时可按需逐项提交。常规来源表无需依赖专项结果。

| 作业 | 产物与核对内容 |
|---|---|
| `sbatch recount.slurm` | recount/counts.tsv。根据 03b/check/shared.tsv 从四行式 FASTQ 独立复数。含零计数参考 |
| `sbatch panel_map.slurm` | recount 和 index 完成后，对整张重叠表单独比对。结果在 panel_map/，未检出的参考也可查坐标 |
| `sbatch context.slurm` | 按 03b 的逐位置表复核，核基因组按原序列取回检查。context/ 中的 regions.tsv.gz 给出 1-based 闭区间和相对注释方向，overhang_5p、overhang_3p 为两侧超出碱基数。基因跨度可含内含子。other_candidate 为未入主库的候选，不与 main 合并 |
| `sbatch panel.slurm` | annotation 和 context 完成后执行。对照每个样本原始计数、方向、分型和位置数。panel/shared.tsv 为全部记录，added.tsv 为无 Rfam 匹配的新增部分，samples.tsv 为样本汇总，boundaries.tsv 按边界类型列位置数 |

panel 中 OBSERVED 表示至少一条全长精确匹配的 Clean read。NOT_DETECTED 表示处于长度范围内、本批未检出。OUTSIDE 表示清洗范围外，原始计数栏为 0，rpm.tsv 对应值记作 NA。RPM 用单条序列计数除以该样本 Clean 总数再乘一百万，仅用于描述。新增指同一份成熟体清单和同一匹配规则下，用本物种 ncRNA 参考补充 Rfam 后才发现的重叠。

[返回总览](../README.md) · [输入与输出](../docs/inputs-outputs.md) · [Pixi 环境](../docs/pixi.md)
