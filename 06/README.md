# 06　植物 miRNA 候选验证与分级

用 05 的精确双臂和前体进行植物模式评分。结果分别回答三个问题。某个窗口是否通过 miRScore？这对双臂能否在同一批独立文库中精确复现？能否定位到特定基因组位置？本模块不删除序列，不计算差异表达，不启动 07。

[03–07 详图](../docs/workflow.svg) 中的并集确定待整合范围。06a 以 `05/05c/id_map.tsv` 中的窗口为评分单位，06c 以精确双臂为分级单位。四款软件共同检出也须验证。只有一款检出时，使用同一套验证和分级标准。

## 单独运行

在 Linux x86-64 的 `06/` 目录执行 `pixi install --locked`。可单独执行 `pixi run --as-is python -B -m unittest -v` 检查规则。分区与资源按集群调整。无 Slurm 时在同一目录用 bash 分别执行对应脚本。每次只提交一步，确认退出状态、日志及结果齐全后再执行下一步。已有输出目录会停止。重做请保留原目录并换新的工作目录。

| 步骤 | 命令 | 完成后检查 |
|---|---|---|
| 06a　官方评分与核图 | `sbatch 06a.slurm` | `06a/inputs/libraries.tsv`、`06a/mirscore/miRScore_results.csv`、`reads.csv`、两类图与 `06a/structure_check.tsv`。保留 alignments/merged.bam |
| 06b　逐库证据 | `sbatch 06b.slurm` | `06b/windows.tsv` 每窗一行，`libraries.tsv` 每窗每库一行，`genomic.tsv` 每对双臂每库一行 |
| 06c　整合分级 | `sbatch 06c.slurm` | `06c/duplex.tsv` 每对一行，`loci.tsv` 每个暂定位点一行，`homology.tsv` 每条臂序列一行。另看 `boundaries.tsv` 和 `te24.tsv` |

### 需要的输入

06a 遇到空分组、多个样本指向同一个 FASTQ 文件时停止。文件检查能发现软链接或硬链接重复，无法认定同一材料的独立性，也无法区分单独复制的文件。06c 分级前按窗口核对提交记录、文库组别和双臂归属，再对照 05b 的位点、染色体和链。

- 03b 的 `miRNA/mature.fa` 和 `annotation.tsv`。使用与 05 相同的植物 miRBase、PmiREN 参考。已知星形链编号沿用 05b。
- 04 的 `inputs/samples.tsv`、`inputs/reads/<样本>_trimmed.fq` 和 `predictions/all/libraries.tsv`。每行必须代表一个独立生物学文库。多次上机、分 Lane 或重复测序的同一文库在上游合并。样本可来自相同或不同条件。脚本按样本名核对和关联，不按列序或分组名猜测。
- 04 的 `shortstack/aligned/<样本>/<样本>_trimmed_condensed.bam` 和索引，保留 ShortStack 的 NM、XX、XW 标签。更换比对软件或权重定义时先改写并核对 genomic.py。
- 05b 的 `duplex.tsv`、`loci.tsv`、`sequences.tsv`，05c 的 `hairpin.fa`、`mature.fa`、`id_map.tsv`、`not_exported.tsv`。所有位置与注释来自同一组装。TE 可缺省，未检查时写 not_assessed。
- 结果目录的完整路径只用英文、数字、点、下划线、连字符与目录分隔符。miRScore 0.3.7 内部会拼接 shell 命令，输入使用简短别名和相对路径。

**交接给 [07](../07/README.md)**　保留 `06a/inputs/libraries.tsv` 与 06b、06c 全部证据表。重新核查定位还需 04 的逐库 BAM 与索引。用 `mirscore_id` 对照 05c 的窗口，按 `duplex_id` 回查精确双臂。先读 `06c/boundaries.tsv` 的边界冲突，再看 `06c/duplex.tsv` 的分级。一个窗口的官方 Pass 不能直接充当整条序列的 S1 结论。

## 结构图与覆盖图核验

[查看图件与分级路线](../docs/structure.svg) · [核对检查表行数与字段](../docs/inputs-outputs.md#图件检查表)

06a 先用官方算法评分。0.3.7 在生成最终 CSV 时按丰度调整 mSeq 和 msSeq，原生双臂图仍按提交顺序着色，且绘图进程可能尚未写完 EPS。该版没有单独关闭 RNAplots 的选项。准备步骤从锁定安装生成本次工作目录内的 `miRScore_scoring.py` 和 `strucVis_layout.pl`。前者跳过评分和覆盖图完成后的异步 RNAplots 段，覆盖图命令指向后者。保留官方打分代码、CSV、覆盖计算、清理和结束检查。版本或代码边界不符即停止。无需改动 Pixi 安装。

- **双臂结构图**在 `mirscore/RNAplots/{passed,failed}/<ID>_plot.pdf`。按最终 CSV 的两臂坐标，逐条等待 RNAfold、RNAplot 和 ps2pdf 完成。橙色为 mSeq，蓝色为 msSeq，同时给出 5p 或 3p 及前体正向 1-based 闭区间。丰度相等时沿用该次官方顺序。图例不参与分级。06c 的 dominant 按文库投票，可能不同或为空。
- **覆盖图**在 `mirscore/strucVis/{passed,failed}/<ID>.ps.pdf`，显示当前窗口的比对深度。两类图使用 792 × 792 点的单页画布。strucVis 工作副本只改一行绘图布局，用左侧 185 点放色标和文件说明，结构移到右侧并等比缩放至 82%。核查碱基和图注是否分栏。色标表示覆盖深度，不使用双臂图的橙蓝含义。
- **应出图范围**从 `id_map.tsv`、`hairpin.fa`、`mature.fa` 与评分表联合确定。每个有结构的窗口各出两图，包括评分为 Fail 的窗口。只有明确的 `Hairpin structure invalid`、Fail 且缺少计数的窗口记为 NOT_DRAWN。每窗两条检查记录，未登记的 PDF 另列。没有可提交窗口时，06a 按原有规则停止。
- **判定**见 `structure_check.tsv`。mirscore_id 和 kind 确定图件，score 为官方判定，nt 为前体长度，mSeq_arm 为官方臂，file 相对 mirscore 目录。status 为图件核查结果，reason 记录例外。渲染、逐碱基、窗口、链向、图例、标色或文件集合不符时返回失败。正常图件的 PASS 与生物学评分 Pass 各自独立。

在 `06/` 可单独只读复查，按需选择其中一条。复查直接读原图和输入表，不依赖既有核查表。需要留存复查结果时追加 `--report 新文件名.tsv`。遇到错误保留原目录，在新工作目录重做对应步骤。

```bash
pixi run --as-is python -B check_plots.py 06a
pixi run --as-is python -B check_plots.py optional/order
```

06b 提交后先复查主顺序图。order_check 提交后先复查反向图。两次评分在不同目录运行，各自核图，不自动提交后续步骤。本检查适用于本流程 05c 的双臂格式及锁定的 PDF 生成工具。自定义布局、旧版图或第三方图片不在支持范围。

## 评分和分母

**06a**　沿用官方 miRScore 0.3.7、Bowtie 1.3.1、SAMtools 1.24、ViennaRNA 2.8.0、strucVis 1.0.1 和 Ghostscript。命令指定 `-kingdom plant -threads 12`。保持 05c 的窗口和双臂，不使用额外剪切、错配或 rescue。提交的 5p 在前，3p 在后。输出汇总会按丰度交换 m 与 ms，逐库表保留提交顺序。06b 用序列与前体坐标核对两臂，不按列名直接推断功能。

**06b 的前体证据**　分母为当前窗口、当前文库在前体正向的所有完美比对，包含多重匹配。按位置计数，不能跨窗口求和。每条 read 只代表一次观测，不同窗口与不同软件均不能增加重复数。坐标为 1-based 闭区间。

| 指标 | 含义 |
|---|---|
| box_5p、box_3p | 复现 0.3.7 的区间包含逻辑。read 完全落在单臂向两端各扩 1 nt 的区间即可，因此可能计入内部较短的片段 |
| official_n | 官方逐库读数合格的库数。两臂均有 reads，合计至少 10 条，官方精确度至少 75%。窗口还须满足官方结构要求才能 Pass |
| P0 | 两条臂均按精确首尾计数后求和，除以前体分母。零分母为 NA |
| P1 | 每条 read 的起点和终点相对同一条臂分别相差至多 1 nt 后计数，两臂求和除以同一分母 |
| strict_n | 两臂近端计数各至少 1、合计至少 10，且未经舍入的 P1 ≥75% 的文库数 |
| exact_n | 上述严格合格文库中，5p、3p 各有至少一条全长精确 read 的文库数。median_p0 和 median_p1 在严格合格文库内取中位数 |

**06b 的基因组证据**　对同一 L 内所有双臂取最外侧坐标并各延伸 10 nt。所有边界共用同一窗口。仅保留完整落入区间、无错配、无缺口的主比对，以 XW 计数，同链和反链分开。P1 使用同链分母。near_shared 为能同时支持多个边界的近端读数，near_exclusive 仅支持当前方案。start_5p 和 start_3p 要求在近端范围内且相应臂的转录方向 5′ 端准确。负链按高坐标作为 5′ 端。

- placed_n 要求前体与基因组在**同一个文库**都达到严格阈值且两臂精确检出。
- anchored_n 在此基础上要求同链多于反链，至少一条全长臂在参考中仅有一个精确位置，且在此处有 XX=1 的定位读数。另一臂允许多重匹配。分配权重基于同一批原始 reads，不构成新的独立重复。
- 一个位置未获得分配读数，不足以否定该条序列的表达。高重复、基因组重复复制和组装缺失均可影响定位，不能用 Tier1 作为唯一的序列保留范围。

## 选择与分级

1. 每个精确双臂组合 D 内按窗口官方 Pass 优先、strict_n 降序、合格文库 P1 中位数降序、输入编号升序选代表。最后一项仅用于并列时保持一致。若同一 D 的不同窗口兼有 Pass 和 Fail，标记 window_sensitive。保留全部窗口。无 Pass 时代表列仅指向一条诊断记录。
2. 每个严格合格且精确双臂均出现的文库按全长计数较高的一臂记一次，平局不记。dominant 是胜出文库较多的臂，票数相等时留空。stable 表示优势臂至少赢得 2 库，长主产物需 4 库。丰度和票数均无法直接证明哪一臂装载 AGO。两臂分别在多库占优时应同时保留。
3. 同一暂定位点 L 中，只有一个 D 通过时将其作为工作边界。多个 D 通过时，只有一套 exact_n 达到重复要求才优先。多套均达标则按 5′ 或 3′ 差异并列，无达标组合时留作未决。P1 可能大量共用，不能按其最大值裁决相邻边界。preferred 不是唯一生物学边界的证明。
4. 以优势产物为准，23–24 nt 采用至少 4 库的增强要求。未分出主臂且两臂均为 23–24 nt 时同样处理。若 24 nt 只在另一臂，主产物为 20–22 nt，按常规产物处理。te24.tsv 包含任一臂 24 nt、两臂均被重复 GFF 区间并集完整覆盖的组合。这里包括未分类重复。已分类转座子的覆盖另见 [07d](../07/README.md)。
5. 同源标注与评分分开。identical 为植物成熟体全长完全一致。similar 沿用无缺口、偏移至多 2 nt、错配至多 2、错配加未对齐端碱基合计至多 3 的近似检索，保留等优参考编号。no_match 仅表示本库和本条件无命中。数据库标签、TE 重叠和预测软件数不单独升级或否决。

| 等级 | 判定规则 |
|---|---|
| Tier1 | 官方 Pass，20–22 nt 优势臂在至少两个文库胜出，至少两个文库达 anchored_n，代表前体不超过 300 nt，当前 D 为优先边界，无 05 的冲突编号、窗口通过状态分歧及其他 ncRNA 来源标签 |
| Tier2 | 有官方 Pass，未满足上项全部条件。保留原因与每条臂。23–24 nt 长主产物在 06 缺乏独立发生途径或功能实验证据，即使满足四库要求也保留为候选 |
| Tier3 | 所有已提交窗口官方 Fail。不能直接认定为 siRNA，也不能推出没有表达 |
| NOT_SCORED | 05c 已记录不能导出且该 D 没有评分窗口。缺少应评分的官方记录会报错，不能当成 Fail |

L 表给出该位点所有 D 中证据最高的一级，未通过的备选仍保留。上述分级是本流程的保守选择。T1 对多拷贝家族以及低深度文库更严格。依据来自[植物 miRNA 注释建议](https://academic.oup.com/plcell/article/30/2/272/6099069)和[miRScore 原始论文](https://journals.plos.org/ploscompbiol/article?id=10.1371/journal.pcbi.1013663)，其中唯一定位、同反链比较、代表选择与分级为项目规则。TE 来源的长 miRNA 已有[水稻研究实例](https://doi.org/10.1111/jipb.13413)。

## 可选的双臂顺序核验

对首次使用的物种、边界冲突或重要候选，建议增加一次相同样本、相同前体的顺序对照。需要与 06a 相近的计算和存储资源。不改动 06c。

1. 在 06 目录单独提交 `sbatch optional/order.slurm`，按 3p 在前、5p 在后重新提交同一批序列。完成后查看 `optional/order/mirscore/`。
2. 06c 与顺序对照完成后，单独提交 `sbatch order_check.slurm`。查看 `order_check/windows.tsv` 中的结构推算端点和两次官方结果。若结构无效导致整窗未输出逐库行，则保留缺失。其他计数差异或技术缺失会停止。
3. `order_check/duplex.tsv` 的 order_sensitive 表示至少一个窗口改变 Pass 或 Fail。robust_tier1 表示一级且没有窗口改变判定。不可用两次结果取并集增加通过数。原始得分、前体位置和支持文库始终可追溯。

若计划保留顺序敏感性标记，应在提交 07a 前完成以上检查。未评估时该列为缺失值。可选顺序的检查表为 `optional/order/structure_check.tsv`。06 的两种图与 04 的 ShortStack 图独立核验。

至此停止。

[返回总览](../README.md) · [输入与输出](../docs/inputs-outputs.md) · [Pixi 环境](../docs/pixi.md)
