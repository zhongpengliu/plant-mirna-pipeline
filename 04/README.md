# 04 · 植物 miRNA 候选发现

[作业与资源](../docs/jobs.md#04-两条候选路径) · [输入输出清单](../docs/inputs-outputs.md) · [Pixi 配置](pixi.toml) · [版本锁定](pixi.lock)

| 开始和交付 | 在 `04/` 目录操作 |
|---|---|
| 初次安装 | `pixi install --locked --all` |
| 输入 | 从 02c、03a 和 `resources.toml` 准备 `inputs/`。参考分支与证据汇总还要用 03c。先安装 06 环境再运行 `00_reference.slurm`。 |
| 验收 | 保留四款原生输出、`comparison/`、`evidence/` 与逐库 BAM。参考模式另交 `reference/` 下的范围、原始登记、模型、去向和计数面板。核对样本覆盖和全部必要图件后再交 05。 |

用同一批放行的单端 small RNA 和同一核基因组运行四个预测器。本物种参考分支可与预测并行，两路在 05a 汇合。每一步完成后停止。

## 参考分支

在 03a、03b、03c 和下方 `00_prepare` 通过后，在 06 目录单独运行 `pixi install --locked`，再从 04 执行 `sbatch 00_reference.slurm`。无 Slurm 时可运行 `bash 00_reference.slurm`。该任务借用 06 的 Bowtie 1.3.1 和 ViennaRNA 2.8.0，保留所有原始文库供四软件使用。无需安装新的预测器。

- 从 `resources.toml` 的 `species_code` 与 03b 配置指定的植物物种表取得学名。无代码对应时明确填 `reference_taxon`。两者矛盾、FASTA 与注释错配、文库身份错误均停止。本物种无条目时允许输出空参考表，须检查物种名称。无可靠本物种参考可直接选 05 的仅预测模式。
- `reference_sources` 缺省为 `["miRBase", "PmiREN"]`，也可只保留其中一项。这里只限定参考提名，不重写四款软件的内部数据库和 06 的全植物同源查询。仅运行四软件时显式选择 `--prediction-only`。
- `reference_subspecies` 缺省为空。仅当目标为二名法学名时，才可另列 03b 中属于该物种的完整 `属名 种名 subsp. 亚种名`。名称按完整字符串匹配。指定的亚种在所选库中没有成熟体、来源无效、重复名称或未知的 `reference_` 配置键均停止。未指定的亚种只登记，不自动纳入。不映射变种、品种、异名或其他拼法。
- 输入为 `03b/miRNA/annotation.tsv` 及同目录三类 FASTA。对指定物种按数据库、角色、编号和前体关系取记录。成熟体与星链要求同向全长一致。按 `01-02/library_profile.toml` 中的清洗长度确定可精确计数范围。未知碱基和范围外成熟体在 `outcomes.tsv` 单列。星链或发夹子串不能独自提名成熟体。无丰度门槛。
- 在 03a 同一核组装上用 Bowtie `-v 0 -a` 查双链所有位置，逐一核对整条前体。长于 256 nt 时只用前 256 nt 检索，仍然要求全长吻合。保留多位置。无完整匹配不分配位点。
- PmiREN 使用同一编号的明确星链，miRBase 使用同一候选亲本中唯一一对明确的 5p 和 3p 产物。没有可指定的另一臂时只根据原始前体的 RNA.fold 和 miRScore 0.3.7 的 2 nt 突出端坐标约定推断候选。该步骤没有利用读数挑边界。已矛盾的星链不推断替代。推断臂须在 06 逐库核实。显式双臂和推断双臂都要核对区间、重叠、方向和唯一出现位置。

| 文件 | 统计单位及核对要点 |
|---|---|
| `reference/scope.tsv` | 目标学名、相关亚种、来源、版本、选择状态及原因。成熟体、星链、前体均按登记条数统计，含不可测项。选择范围与该来源有无记录分开表示 |
| `reference/scope_records.tsv` | 上述学名下的成熟体与星链原始登记。用 `taxon + source + role + accession` 回查。已选和未选记录均保留，未选条目不提名 |
| `reference/outcomes.tsv` | 所选成熟体与候选亲本、位置的去向。无法配对、越界、重复、冲突、前体无精确位置等有独立原因 |
| `reference/models.tsv` | 亲本以 `taxon + source + parent` 区分。记录 `basis` 与正链坐标系的 1-based 闭区间。负链 5p 在高坐标侧。多来源可对应同一套双臂 |
| `reference/panel.tsv` | 每条完整序列一行，`taxon` 列出贡献注释或模型的学名。分列成熟体、星链与模型编号，03c 来源表的逐库读数按样本名连接。纯星链没有模型时只提供角色注释 |

例如同一序列在两个学名下各有一个完整前体，先分别核对亲本，05 按坐标和完整双臂去重。07 仍只取一个逐库读数。提名范围可改变可评分的双臂和边界竞争，不能依靠增加参考条目提高等级。

接下来核实模型来源，确认四软件汇总及证据完整，单独在 05 下运行 `sbatch 05a.slurm --reference`。04 不自动启动 05。

## 输入和软件

从 Linux x86-64 的 `04/` 目录提交。按本地集群选择 Slurm 分区并核对资源。每次运行使用新目录，脚本拒绝覆盖已有的结果目录。保留目录及其日志便于定位失败的步骤。

- 01–02 的 `samples.tsv`、`release.tsv` 及 PASS 行对应的四行式单端 Clean FASTQ。与 03c、03d 共用[放行核对](../01-02/README.md)。编号以字母或数字开头，后续只使用字母、数字、下划线和连字符，避免外部工具按点号截断。工作路径不含空格和逗号。
- 03a 的 `01_genome/genome.fa`、`genome.fa.fai`、完整 Bowtie 1 索引 `genome.*.ebwt` 或 `genome.*.ebwtl`。使用同一核组装。此处不读取蛋白编码基因的 GFF3 或 CDS。03b、03c 和 03d 的来源标签不决定哪些 reads 进入预测。
- 复制 `resources.example.toml` 为 `resources.toml`，填写物种代码、miRador 源码根目录和 miRDeep-P2 的外部 Rfam 索引前缀。两条路径都以 `04/` 为起点，也可使用绝对路径。只在新项目的配置不存在时复制。
- miRador 使用[固定源码提交 c68c153](https://github.com/rkweku/miRador/tree/c68c1536ce272f49d7803044e1120b7e3cc23345)，需带 miRador.ini、miRador、drawPrecursor 和本地 miRBase 22.1。miRDeep-P2 需要四类 ncRNA 的 Rfam 15.1 Bowtie 1 小索引 `rfam_index.{1,2,3,4,rev.1,rev.2}.ebwt`，成熟体索引由其安装包提供。miRador 的内部库与 03b 的汇总库分开使用。外部源码和索引均不在模板中。
- 没有四类 ncRNA 的小索引时，可在 03b 的 `rfam.slurm` 完成后，在 04 独立提交 `sbatch 00_rfam_index.slurm`。参见 [Rfam 输入准备](../docs/rfam.md)。已有索引时按实际前缀配置即可。
- 需要 Bash、GNU patch 和 Pixi。先在本目录执行 `pixi install --locked --all`，然后用 `pixi run --as-is -e mirna-core python -B -m unittest` 验证小型测试。环境按工具分开。miRador 使用 Python 3.7 的历史组合，切换平台或升级依赖须另行验证。

## 每次单独提交一个步骤

先运行 `sbatch 00_prepare.slurm`。脚本将放行文库按样本名排序，核对 FASTQ 行数与放行计数，准备共享 FASTQ 和索引链接。查看 `inputs/samples.tsv`，下列数组的上限按该表实际数据行数设置。在提交数组前执行 `n=$(awk 'END {print NR-1}' inputs/samples.tsv)`，确认 n 为正整数。`%3` 仅限制最多同时处理三个任务。

| 输入条件 | 独立命令 | 完成后查看 |
|---|---|---|
| 00_prepare 完成，`resources.toml` 的 `rfam_index` 已就绪 | `sbatch --array="1-${n}%3" 01_mirdp2.slurm` | miRDeep-P2 逐库的 `mirdp2/<样本>/*_trimmed/*_filter_P_prediction` 和 progress_log |
| 00 完成 | `sbatch --array="1-${n}%3" 02_collapse.slurm` | sRNAminer 使用的 `collapsed/<样本>/<样本>.fa`，总丰度须与 Clean 相等 |
| 00 完成 | `sbatch --array="1-${n}%3" 03_align.slurm` | ShortStack 的 `shortstack/aligned/<样本>/`，各库 BAM、CSI 和比对统计 |
| 00 完成 | `sbatch 04_mirador.slurm` | `mirador/all/run/finalAnnotatedCandidates.csv`、summary.txt 及 libs/ |
| 02 完成 | `sbatch 05_srnaminer.slurm` | `srnaminer/all/run/miRNA_identification/` 内的逐库表、最终 XLS 文本表及 GFF3 |
| 03 完成 | `sbatch 06_shortstack.slurm` | `shortstack/all/structure_check.tsv`、`run/` 的 Results.txt、Results.gff3、mir.fasta、strucVis 和多库 Counts.txt |
| 01、04、05、06 全部成功 | `sbatch 07_collect.slurm` | `predictions/all/counts.tsv`、calls.tsv、libraries.tsv |
| 07 完成 | `sbatch 08_compare.slurm` | 全样本四工具比较，输出到 `comparison/` |
| 08 与 03c 注释完成 | `sbatch 09_evidence.slurm` | `evidence/sequence_reads.tsv`，05b 必读的完整臂序列和逐库计数 |

00–09 是 **04 目录内的任务编号**。提交前查看依赖任务的 Slurm 退出码及日志。每个软件的临时文件可能远大于 FASTQ，尤其是 miRDeep-P2 的全命中比对文件。先确认存储空间和作业额度。不要在登录节点全量运行。

### 并发出图与独立复查

从 `04/` 提交。每个组合独占 `shortstack/<组合>/`，已有目录立即停止。脚本在该目录启动 ShortStack，保持基因组、BAM 和输出的绝对路径。strucVis 调用 RNAfold 时在当前目录读写固定名 `rna.ps`。只改变 `--outdir` 或 `TMPDIR` 无法隔离此文件。并发时每个组合仍使用相同的原生线程数和预测参数。

该子进程将 Ghostscript 页面设为 792 × 792 点，容纳 ViennaRNA 的 700 点画布，避免较宽结构在默认纸张边缘被裁。此设置只影响绘图，不传递给其他步骤。

本目录的 `06_shortstack.slurm` 检查所有 `MIRNA=Y` 位点。先核对 Results.txt、GFF3 发夹与 mir.fasta，并按链向校对双臂与前体。随后读取同名 `strucVis/<ID>.txt` 和 `<ID>.ps.pdf`，检查坐标、链向、簇名、前体序列和文本折叠串。用锁定的 Ghostscript 渲染单页并按绘制顺序读取 5′ 后的碱基，逐碱基核对前体。本目录的 `07_collect.slurm` 收集当前组合时再次读原件，防止单独提交时漏过上次失败或后续损坏。

核查表的 `locus` 是原生簇名，`location` 为 1-based 闭区间及 plus/minus，`nt` 为前体长度，`status` 和 `reason` 记录逐图结果。合法零 Y 且没有多余图件时只写表头。缺图、空白、错配、多余文件和渲染失败都使该组合非零退出。若源表缺失或相互矛盾，建表前即停止，检查 Slurm 日志。保留失败现场，在新工作目录重做受影响组合。不要删去候选或借用另一组合的图。图件检查不产生评分。

只读复查全样本可在计算节点单独运行下行命令。留一时用实际的 `without_<样本名>` 代替 `all`。省略 `--report` 不写文件，如需另存须指定新路径。

```bash
pixi run --as-is -e mirna-core python -B check_structures.py shortstack/all/run
```

### 可选的留一与历史对照

做留一时先完成所有组合的 07，再统一提交一次 08。对每个要单独排除的样本，分别给 04、05、06、07 的提交命令添加 `--omit 样本名`。每次只省略一个，全部写入对应的 `without_样本名` 子目录。01–03 逐库运算与组合无关，只做一次。每次联合预测都从入选文库重新计算。ShortStack 共享其逐库 BAM，包括相同的多重比对权重。miRDeep-P2 留一直接使用其余文库的独立结果。

同样本、同组装的历史结果可用 `sbatch 07_collect.slurm --legacy ../baseline/modules/04_discovery` 单独读取。此兼容入口只支持旧项目的目录布局、同版原生结果和同级 `02_trim_clean/results/clean_stats.tsv`。只比较历史候选，不认证其附图。常规流程不依赖历史目录。

例如分别留出 X、Y、Z 并完成旧版核对后，运行 `sbatch 08_compare.slurm --omit X Y Z --legacy`。没有旧版时省去 `--legacy`。没有留一时省去 `--omit` 及其后样本名。

**进入 05 前必须执行 09_evidence。** 先核对 `inputs/samples.tsv` 和 03c 的 `annotation/summary.tsv` 中每库及全批 Clean 总数。随后按名称定位样本列，按完整序列匹配 `annotation/sources.tsv.gz`。可用 `--panel 文件.tsv` 附加预先固定的关注序列，要求含唯一的 sequence 列和任意标签列，使用大写 DNA。用 `--markers ../03d/counts/markers.tsv` 追加已有的跨类群标签。查看 `evidence/sequence_reads.tsv`、`lost_support.tsv` 和可选的 `panel.tsv`。这一步不调用定量模型。

**交给 05 前**　逐库数组核对每一项的退出码。保留四款工具的完整目录、`comparison/duplex.tsv` 和 `evidence/sequence_reads.tsv`。核对 `all` 列非空的精确双臂并集，单工具支持的组合也进入 05。每家工具都必须成功解析，未完成的任务不能记作零候选。

## 固定的分析口径

| 方法 | 所用参数与输出解释 |
|---|---|
| ShortStack 4.1.0 | 逐库 `--align_only`，按组 `--bamfile --dn_mirna`。只取 MIRNA=Y 并核对 mir.fasta。1 RPM 对应的绝对最低深度随文库总量变化。XW 为比对分配权重，多重比对取整会使合计与 Clean 略有差异 |
| miRador | medium，RPMThreshold=0，normalizeBy=all。保留最终 CSV 的每行，两臂相互列为 miR 与 Star 时，精确双臂只计一次 |
| miRDeep-P2 1.1.4 | 默认 15 个定位上限、基因组零错配、前体长度阈值 300 nt。去除内部 ncRNA 匹配后，命中自带成熟体库或达到 10 RPM 的序列可进入候选搜索。8 列最终表给出主臂。另一臂只由同一个预测块的结构恢复，不能据此推断已检出相应 reads |
| sRNAminer 1.1.2 | 官方折叠器保留丰度，miRNA_identification 使用 20–24 nt、maxLoopLen 300、1 个错配和最多 20 个定位。配对核对作者最终表及 GFF3 |

**miRDeep-P2 排序。** `01_mirdp2.slurm` 在本任务内设置 `LC_ALL=C`、`LANG=C`，保留 GNU `sort +3 -25` 原排序键。因为核心程序在第 4 列前体编号改变时结算上一组，区域排序可能把相同编号拆开。补丁在核心程序前用 `compat/check_signatures.awk` 核对 10 列签名、前体编号、连续性和排序前后行数。两份输入均空允许通过此检查，仍须满足主程序结束标记和文库总数。查看 `logs/p2.*.log` 的签名行数、前体数和候选数。失败时保留该样本目录，排查软件版本和输入后另建目录重跑。

`compat/` 保存兼容补丁。miRDeep-P2 在独立副本修正 FASTQ 转换路径、第二次 Bowtie 的线程数和空前体处理。通过 bash -e 传递失败。1.1.4 报告的坐标在读取时正链减 1、负链加 2，按旧版规则同时核对前体及双臂与参考基因组。其他版本不能直接套用。miRador 保留逐库调度补丁及官方筛选，sRNAminer 将 Bowtie 线程与后续并发数分开并检查各库结果和最后一步日志。任一未匹配的表格记录或坐标错误均停止相应核验。若 sRNAminer 报所有库零候选，保留原始逐库结果并单独报告，不生成空的已完成合并表。

## 如何读比较表

先看 `comparison/agreement.tsv` 的 `cohort=all`、`unit=duplex` 行。`union = one + two + three + four`，四列是互斥的支持数分组。**进入 05 的是并集**，`one` 也保留。`four` 是四者交集。`comparison/overlap.tsv` 同一范围的六个 `shared` 会重复包含多工具共同候选，不能相加。可对照[四对虚构候选的示意图](../docs/workflow.svg)。

做过留一或历史对照时，`comparison/duplex.tsv` 还会出现只在其他组合出现的双臂。只取 `all` 列非空行与全样本 `union` 核对。05a 会从原生结果复核这组双臂及其支持软件，随后由 05c 生成评分窗口。

- `counts.tsv` 列原生行数、软件主列的序列和位点数、完整双臂数以及两臂中出现的序列和位点数。miRador 的主列可包含两臂。不要把四种原始行数当作同一种计量单位。
- `duplex.tsv` 用染色体、链和两臂各自的 1-based 闭区间及完整 DNA 序列作键，按基因组低坐标到高坐标排列。主臂互换不影响匹配。前体边界差异不参与计数。任何一条臂移 1 nt 即为不同组合。缺另一臂的记录不进入这张表，原记录保存在 calls.tsv。
- `arm_sequence.tsv` 只看两臂中任一条的精确序列，统一 U 为 T。`arm_site.tsv` 同时要求位置一致。`first_sequence.tsv` 和 `first_site.tsv` 限于软件主列。多拷贝序列可能对应多个位点。Union 是集合并集，不能作为已确认 miRNA 名录。
- `agreement.tsv` 统计恰有 1、2、3、4 款软件支持的数量。`overlap.tsv` 两两比较。`changes.tsv` 从左到右读，only_left 为减少，only_right 为新增，kept_left_pct 是交集除以左集，jaccard_pct 是交集除以并集。
- `lost_support.tsv` 将某工具或工具并集留一后未再报告的臂序列，与被省略样本、其他样本、同组其余样本的 03c 完整序列 reads 数并列。无匹配可来自切剪长度范围、异构体或仅由结构推断的另一臂。多重比对时全长同序 reads 不能唯一归到某一前体。

### 重复运行与格式检查

读取 ShortStack 的 `mir.fasta` 时只拼接同一标题下的行。核对 Y 簇、前体、成熟臂与另一臂的编号、方向和区间。拒绝缺臂、重复或长度不符的记录。原始 FASTA 原样保留。

`compat/miRDP2_order.patch` 只应用于各文库的独立脚本副本。成熟体仍按丰度降序选择，发夹上的读段仍按起点升序排列。完全并列时按原始 read ID 字典序排列。此 ID 来自按序列排序的折叠记录，不能把定序当作某个候选更可信的证据。补丁应用失败时检查软件版本，停止本库。

**交接检查**　本目录的 00–09 都是 04 内部作业。[05](../05/README.md) 需要四款工具原件和 07–09 的汇总表。[06](../06/README.md) 还要使用 `inputs/reads/`、`predictions/all/libraries.tsv`、逐库 BAM 与索引。仅复制候选表无法复查原始证据。

[返回总览](../README.md) · [图件核验路线](../docs/structure.svg) · [输入与输出](../docs/inputs-outputs.md) · [Pixi 环境](../docs/pixi.md)
