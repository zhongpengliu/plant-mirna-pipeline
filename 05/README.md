# 05 · 多软件 miRNA 候选整合

**一个候选位点可以有多套剪切边界。一条序列也可以出现在多个位点。** 05 保留两种对应关系。它不判断 miRNA 真伪，不删除 reads，不选择最高分或软件投票最多的版本。

05a 核对 [04 全样本并集](../04/README.md#如何读比较表)，不按交集筛选。核查时，`05b/duplex.tsv` 的数据行数应等于 04 全样本精确双臂的 `union`。`05c/id_map.tsv` 按评分窗口计行，同一双臂可能对应多个窗口，也可能因窗口限制无法导出。

## 如何运行

在 Linux x86-64 的 `05/` 下操作，分区按集群配置修改。每步只读取已完成的上一步结果，已有输出目录会报错。重做时使用新工作目录并保留原目录。

1. 运行 `pixi install --locked`。用 `pixi run --as-is python -B -m unittest -v` 可单独运行合成测试。
2. 保留 `../03a/01_genome/` 下的 `genome.fa`、`.fai`、`summary.tsv` 及已登记的 `TE.gff`。05a 检查 `../04/inputs/genome.fa` 指向同一物理文件，且两份 `.fai` 内容一致。05b 按 [03a 的登记](../03a/README.md) 核对可选 TE 文件。确认 04 完成 07–09 并保留四款软件的原生结果。05 复用 04 的 readers.py 和 collect.py，不需要在本环境安装四个预测器。
3. 逐步提交下表命令。查看每步退出码、`logs/` 和输出后，再提交下一步。

| 阶段 | 单独命令 | 核对要点 |
|---|---|---|
| 05a 来源 | `sbatch 05a.slurm` | `05a/sources.tsv` 每行对应一条双臂完整的原生记录。按 `05a/mirador_ids.tsv` 的 `final_id`、`precursor_id` 和 `basis` 追溯名称映射。缺第二臂时单列 `05a/unpaired.tsv`，不捏造另一臂 |
| 05b 整合 | `sbatch 05b.slurm` | `05b/loci.tsv`、`duplex.tsv`、`sequences.tsv`、`relations.tsv`。核对工具支持、边界差异、同库检出及多位置序列 |
| 05c 输入 | `sbatch 05c.slurm` | `05c/hairpin.fa` 每条对应 `mature.fa` 的两条臂。查看 `id_map.tsv` 和 `not_exported.tsv` 后停止 |

三步均只使用 Python 标准库。无 Slurm 时在相同目录、相同 Pixi 环境下分别执行对应 slurm 文件最后一行即可。

**跨运行核对**　05b 按完整序列排序后分配序列编号。候选集合变化时，数字编号可能随之改变。用完整序列核对 07 的表达，用同一参考上的双臂坐标及序列核对 06 的候选，用 `05c/id_map.tsv` 追溯各评分窗口。

## 数据与规则

**05a**　主清单为 `../04/predictions/all/calls.tsv` 和同目录的 `libraries.tsv`，用 `../04/comparison/duplex.tsv` 中 all 非空的精确双臂及工具集合核对。坐标为参考正链 1-based 闭区间。序列为转录方向的大写 DNA。5p 在负链上位于高坐标侧。保留软件原编号、文库及主列所对应的臂。联合预测的 library 留空。

- ShortStack 用 `shortstack/all/run/mir.fasta` 的原始簇记录。
- `05a/mirador_ids.tsv` 每条最终记录一行。列为最终名称 `final_id`、原始 FASTA 名称 `precursor_id`、依据 `basis`。有注释前表时，检查前后表共有的全部非名称列，要求双向唯一，允许部分原始候选未入选。新增的分类说明不作匹配依据。无前表时只接受原始编号完全相同的记录。歧义、冲突和错配均停止。
- miRador 从 `mirador/all/run/precursors.fa` 读取基因组正向前体。按链转换后由两臂共同定位，须唯一匹配参考。互指的两条记录各自保留，但支持工具只计一次。
- miRDeep-P2 用 `mirdp2/<样本>/<样本>_trimmed/*_filter_P_prediction` 的原前体。只有原生前体位置按 04 的 1.1.4 规则换算。已校正的臂不再平移。另一臂为结构推断。
- sRNAminer 用 `srnaminer/all/run/miRNA_identification/miRNA.gff3` 中的 miRNA_primary_transcript。若版本、格式、坐标或参考不符，先检查输入，不能通过平移或截短强行匹配。

**05b**　同染色体同链、两条臂的起止及全序列均相同才共用 D 编号。不同前体外缘和主列互换不拆分 D。仅当原始前体相交、四端分别相差至多 1 nt，且组内两两都满足，才共用 L 编号。若出现 A–B、B–C 可合并而 A–C 不可合并，整个相连区域保留独立编号并共享 conflict_id。L 是暂定候选分组，不能直接解释成独立基因。±1 nt 为本流程分组口径。

| 表 | 关键字段 |
|---|---|
| sources | R 为来源，D 为精确组合。primary_arm 记录软件主列。pre_start/end 和 pre_seq 为延伸前的预测 |
| loci | L 为暂定位点。pre_min/max 只描述原始前体范围，不用于折叠。locus_tools 为组内工具并集 |
| duplex | duplex_tools 为该对的精确支持。co_libraries 是同一个样本中两臂全长序列各至少检出 1 条的样本数。TE_nt 为该臂坐标与 TE 并集相交的碱基数，无注释写 NA。nc 来自 04 的序列标签 |
| sequences | S 为非冗余完整序列。locus_count 统计 L，arm_site_count 统计实际臂坐标及链，precursor_count 统计原始前体区间及链。primary 统计软件主列，named 仅统计除互指型 miRador 外的主列，两者均不表示成熟体已确认 |
| relations | 同链原始前体相交的组合。within_1nt 为近邻。one_arm_exact 为同侧共用一臂。opposite_arm_exact / overlap 为同一区段分别位于两种前体的 5p 和 3p。位移按转录方向计算 B 相对 A 的偏移，正值指向 3′ |

样本顺序以 `predictions/all/libraries.tsv` 为准，逐样本丰度按列名从 `../04/evidence/sequence_reads.tsv` 提取。不同位点共享的 reads 只在 S 表计一次。D 表中的 reads 供逐行查看，不可跨行求和。两个臂序列在同一文库检出不能证明它们由该前体产生。TE、ncRNA、长度及支持工具数只供核查。

**05c**　同一精确组合的两臂外侧各保留至少 10 nt。仅向参考补不足的部分，较长原始侧翼完整保留。D、提交区间和序列一致时共用一个输入 ID，并汇总所有 R。不同 D 或不同窗口分别导出。窗口越界、短于 50 nt、非 ACGT、臂在前体内重复出现时列明未导出原因。此处按已核对的 miRScore 0.3.7 输入习惯准备。FASTA 后缀 -5p 与 -3p 表示相对位置。5p_pos 和 3p_pos 均从提交前体的第 1 个碱基起算。

ID 仅在本次运行中关联。跨项目或跨版本匹配必须使用相同参考、坐标和完整序列。

**交给 [06](../06/README.md)**　以 `05c/id_map.tsv` 的 `mirscore_id` 为准，`hairpin.fa` 每窗一条同名记录，`mature.fa` 对应两条后缀为 `-5p` 和 `-3p` 的记录，再用 `duplex_id` 回到 `05b/duplex.tsv`。逐对检查是否有可提交窗口，无窗口的双臂须能在 `05c/not_exported.tsv` 追溯原因。整批没有可提交窗口时不能运行 06a，不能把未评分的双臂算作评分失败。

## 可选历史对照

仅在同物种、同一组装、04 已读入同批历史候选且保留 legacy 列时，另行运行 `sbatch compare_legacy.slurm ../baseline/05_consensus/results_v3`。旧目录需有 02_verified.tsv、03_locus_members.tsv 和 mirscore_input/id_map.tsv。该入口适用于旧项目的双臂格式，不是通用输入要求。

查看 `comparison/counts.tsv` 及其四张明细表。位点先按至少一对精确组合相同核对，再用两版候选的共同分组规则核对仅差 1 nt 的替换。若跨版本无法一对一匹配则停止历史比较。评分输入比较包含提交序列，原始 ID 对应关系保留。历史候选不参与 05 主分析。

[返回总览](../README.md) · [输入与输出](../docs/inputs-outputs.md) · [Pixi 环境](../docs/pixi.md)
