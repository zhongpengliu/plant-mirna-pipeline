# 单步作业索引

[技术路线](route.md) · [输入与输出](inputs-outputs.md) · [环境和外部程序](pixi.md) · [提交后怎么检查](pixi.md#单步提交与失败处理)

[01-02](#01-02-文库质控与清洗) · [03a](#03a-核组装和注释) · [03b](#03b-小-rna-参考库) · [03c](#03c-完整序列与来源) · [03d](#03d-跨类群诊断) · [04](#04-两条候选路径) · [05](#05-精确双臂与评分窗口) · [06](#06-加工证据与边界裁决) · [07](#07-非冗余定量与交付) · [08](#08-表达检验和稳定性) · [09](#09-候选靶标与逐比较关联) · [10](#10-降解组核验) · [11](#11-功能与网络) · [12](#12-正式表与离线报告)

每行都是独立入口。先进入标题中的目录，准备相应的 Pixi 环境与前置输入。点击命令可查看完整脚本。按需选择分支，每次只提交一行，确认退出和交付文件后再继续。目录编号和脚本内部编号分开读，例如 04 中的 `07_collect.slurm` 仍属于候选发现。

资源列依次为脚本申请的 CPU、内存和时限（时、分、秒），数组按单个元素计。实际需求取决于文库数量、基因组大小、重复程度及评分窗口数。分区和时限可在提交时指定。下表日志文件均在模块内的 `logs/`，`%j` 为作业号，`%A_%a` 为数组号和元素号。表中只列优先检查项，完整验收条件见各模块手册。

## 01-02 文库质控与清洗

[01-02 模块手册](../01-02/README.md) · [Pixi 清单](../01-02/pixi.toml) · [锁文件](../01-02/pixi.lock)

01b 的 A、B、C 分别提交，保留中间文件到 02c。02c 后若要汇总页面，单独执行 `pixi run --as-is -e mirna-qc python -B scripts/02_report.py`。需要旧版对照时先完成可选比较，并按手册在首次生成报告时加入 `--compare`。基线参数需换成可读的同批目录。

| 独立命令 | 何时运行 | 优先检查 | CPU / 内存 / 时限 | 日志 |
|---|---|---|---|---|
| [`sbatch 01a_raw_qc.slurm`](../01-02/01a_raw_qc.slurm) | 样本表、配置和原始 FASTQ | `01a_raw_qc/raw_qc_summary.tsv` | 6 / 12G / 01:00:00 | `01a.%j.log` |
| [`sbatch 01b.slurm A`](../01-02/01b.slurm) | 01a 完成，按样本提名 | `01b_prediction/predictions.tsv` | 6 / 24G / 01:00:00 | `01b.%j.log` |
| [`sbatch 01b.slurm B`](../01-02/01b.slurm) | A 已完成，固定候选切点 | `01b_decision/decisions.tsv` | 6 / 24G / 01:00:00 | `01b.%j.log` |
| [`sbatch 01b.slurm C`](../01-02/01b.slurm) | B 已锁定，独立验证 | `01b_validation/adapters.tsv` | 6 / 24G / 01:00:00 | `01b.%j.log` |
| [`sbatch 02a_clean.slurm`](../01-02/02a_clean.slurm) | 01b 全批去向齐全 | `02a_clean/cleaning.tsv` | 6 / 12G / 02:00:00 | `02a.%j.log` |
| [`sbatch 02b_clean_qc.slurm`](../01-02/02b_clean_qc.slurm) | 02a 工作文件齐备 | `02b_clean_qc/qc_summary.tsv` | 6 / 12G / 02:00:00 | `02b.%j.log` |
| [`sbatch 02c_retention.slurm`](../01-02/02c_retention.slurm) | 02b 后核对原始和中间文件 | `release.tsv` | 6 / 12G / 02:00:00 | `02c.%j.log` |
| [`sbatch optional/optional_tiles.slurm`](../01-02/optional/optional_tiles.slurm) | 可选，01a 后分来源诊断 | `optional_tiles/` | 6 / 12G / 01:00:00 | `tiles.%j.log` |
| [`sbatch optional/compare.slurm ../baseline/01-02`](../01-02/optional/compare.slurm) | 可选，02c 与匹配基线齐备 | `02_compare/differences.tsv` | 4 / 8G / 01:00:00 | `compare.%j.log` |

## 03a 核组装和注释

[03a 模块手册](../03a/README.md) · [Pixi 清单](../03a/pixi.toml) · [锁文件](../03a/pixi.lock)

按 `reference.toml` 的 `[annotations]` 逐版比较。选好主注释后再填写 `main_reference.tsv`。后续使用完整转录本。

| 独立命令 | 何时运行 | 优先检查 | CPU / 内存 / 时限 | 日志 |
|---|---|---|---|---|
| [`sbatch 01_genome.slurm`](../03a/01_genome.slurm) | reference.toml、组装和可选重复参考 | `01_genome/summary.tsv` | 4 / 24G / 04:00:00 | `genome.%j.log` |
| [`sbatch 02_compare.slurm`](../03a/02_compare.slurm) | 01_genome 完成，基因 GFF3 可读 | `02_compare/versions.tsv` | 2 / 36G / 01:00:00 | `compare.%j.log` |

## 03b 小 RNA 参考库

[03b 模块手册](../03b/README.md) · [Pixi 清单](../03b/pixi.toml) · [锁文件](../03b/pixi.lock)

miRNA、Rfam、tRNA 与 rRNA 准备可分开进行。叶绿体分支另见手册。在一个项目中按实际来源选择一次最终核验方式。

| 独立命令 | 何时运行 | 优先检查 | CPU / 内存 / 时限 | 日志 |
|---|---|---|---|---|
| [`sbatch mirna.slurm`](../03b/mirna.slurm) | 两库原件和物种表 | `miRNA/annotation.tsv` | 1 / 6G / 00:45:00 | `mirna.%j.log` |
| [`sbatch rfam_input.slurm`](../03b/rfam_input.slurm) | 可选，只有分家族原文件时 | `database.toml` 指定的 FASTA | 2 / 8G / 02:00:00 | `rfam_merge.%j.log` |
| [`sbatch rfam.slurm`](../03b/rfam.slurm) | 去重 FASTA 与家族表 | `rfam/summary.tsv` | 1 / 6G / 01:00:00 | `rfam.%j.log` |
| [`sbatch trna.slurm`](../03b/trna.slurm) | 03a 核组装与索引 | `trna_scan/nuclear.out` | 12 / 36G / 12:00:00 | `trna.%j.log` |
| [`sbatch trna_build.slurm`](../03b/trna_build.slurm) | tRNA 扫描与置信分级结束 | `tRNA/loci.tsv` | 1 / 4G / 00:30:00 | `trna_build.%j.log` |
| [`sbatch rrna.slurm`](../03b/rrna.slurm) | 核组装和四个 CM 模型 | `rrna_scan/hits.tbl` | 12 / 40G / 12:00:00 | `rrna.%j.log` |
| [`sbatch rrna_hmm.slurm`](../03b/rrna_hmm.slurm) | 核组装，独立于 CM 扫描 | `rrna_hmm/euk.gff3` | 8 / 20G / 04:00:00 | `rrna_hmm.%j.log` |
| [`sbatch rrna_build.slurm`](../03b/rrna_build.slurm) | 两项 rRNA 扫描均完成 | `rRNA/loci.tsv` | 1 / 6G / 00:30:00 | `rrna_build.%j.log` |
| [`sbatch check.slurm`](../03b/check.slurm) | 主库齐全，含叶绿体时加 --plastid | `check/databases.tsv` | 1 / 6G / 01:00:00 | `check.%j.log` |

## 03c 完整序列与来源

[03c 模块手册](../03c/README.md) · [Pixi 清单](../03c/pixi.toml) · [锁文件](../03c/pixi.lock)

基因组和 ncRNA 比对各有一次 `03_map.slurm`，参数不同。最后四行属于可选的参考重叠核查。

| 独立命令 | 何时运行 | 优先检查 | CPU / 内存 / 时限 | 日志 |
|---|---|---|---|---|
| [`sbatch 01_counts.slurm`](../03c/01_counts.slurm) | 02c 的 PASS 清单与读段 | `counts/samples.tsv` | 2 / 48G / 02:00:00 | `counts.%j.log` |
| [`sbatch 02_index.slurm`](../03c/02_index.slurm) | 03b 核验通过，可与计数并行 | `index/reference.*` | 8 / 32G / 04:00:00 | `index.%j.log` |
| [`sbatch 03_map.slurm genome`](../03c/03_map.slurm) | 计数和 03a 索引 | `genome/bowtie.log` | 20 / 40G / 12:00:00 | `map.%j.log` |
| [`sbatch 03_map.slurm ncrna`](../03c/03_map.slurm) | 计数和 02_index | `ncrna/bowtie.log` | 20 / 40G / 12:00:00 | `map.%j.log` |
| [`sbatch positions.slurm`](../03c/positions.slurm) | genome 比对已完成 | `positions/genome.tsv` | 4 / 20G / 08:00:00 | `positions.%j.log` |
| [`sbatch families.slurm`](../03c/families.slurm) | ncrna 比对已完成 | `families/hits.tsv` | 4 / 12G / 04:00:00 | `families.%j.log` |
| [`sbatch annotate.slurm`](../03c/annotate.slurm) | 两个分支汇总完成 | `annotation/summary.tsv` | 1 / 20G / 04:00:00 | `annotate.%j.log` |
| [`sbatch recount.slurm`](../03c/recount.slurm) | 可选，03b 有重叠记录 | `recount/counts.tsv` | 1 / 2G / 01:00:00 | `recount.%j.log` |
| [`sbatch panel_map.slurm`](../03c/panel_map.slurm) | 可选，recount 与 02_index | `panel_map/genome.tsv` | 4 / 18G / 01:00:00 | `panel.%j.log` |
| [`sbatch context.slurm`](../03c/context.slurm) | 可选，panel_map 已完成 | `context/regions.tsv.gz` | 1 / 18G / 01:00:00 | `context.%j.log` |
| [`sbatch panel.slurm`](../03c/panel.slurm) | 可选，已完成 annotate 和 context | `panel/shared.tsv` | 1 / 3G / 00:30:00 | `shared.%j.log` |

## 03d 跨类群诊断

[03d 模块手册](../03d/README.md) · [Pixi 清单](../03d/pixi.toml) · [锁文件](../03d/pixi.lock)

整个目录可选，04 不读取它的诊断结论。只有需要展示特定对象时才在 `01_count.slurm` 后传入相应清单。

| 独立命令 | 何时运行 | 优先检查 | CPU / 内存 / 时限 | 日志 |
|---|---|---|---|---|
| [`sbatch 01_count.slurm`](../03d/01_count.slurm) | 可选，PASS 文库、来源表和完整 miRBase | `counts/audit.tsv` | 3 / 14G / 02:00:00 | `sourcecount.%j.log` |
| [`sbatch near.slurm`](../03d/near.slurm) | 可选，有待查序列及两套索引 | `near/evidence.tsv` | 4 / 32G / 00:45:00 | `near.%j.log` |
| [`sbatch 02_compare.slurm`](../03d/02_compare.slurm) | 可选，先完成 01_count | `comparison/rates.tsv` | 2 / 4G / 01:00:00 | `compare.%j.log` |

## 04 两条候选路径

[04 模块手册](../04/README.md) · [Pixi 清单](../04/pixi.toml) · [锁文件](../04/pixi.lock)

`00_reference.slurm` 在 04 目录调用相邻的 06 环境。00_prepare 通过后，在 04 执行 `n=$(awk 'END {print NR-1}' inputs/samples.tsv)`。检查 `n` 为正整数，并在同一终端逐项提交数组。`%3` 是同时运行的元素上限。每个数组的全部元素成功后再使用其结果。可选的留一参数见 [04 手册](../04/README.md)。

| 独立命令 | 何时运行 | 优先检查 | CPU / 内存 / 时限 | 日志 |
|---|---|---|---|---|
| [`sbatch 00_prepare.slurm`](../04/00_prepare.slurm) | 放行文库与 03a 组装 | `inputs/samples.tsv` | 3 / 6G / 01:00:00 | `input.%j.log` |
| [`sbatch 00_rfam_index.slurm`](../04/00_rfam_index.slurm) | 按需，未备 miRDeep-P2 专用索引时 | `rfam_index/` | 4 / 16G / 03:00:00 | `rfam_index.%j.log` |
| [`sbatch 00_reference.slurm`](../04/00_reference.slurm) | 参考分支，00_prepare、03b/c 和 06 环境 | `reference/scope.tsv` | 4 / 6G / 01:00:00 | `reference.%j.log` |
| [`sbatch --array="1-${n}%3" 01_mirdp2.slurm`](../04/01_mirdp2.slurm) | 逐库，00_prepare 与专用小索引 | `mirdp2/` | 16 / 40G / 05:00:00 | `p2.%A_%a.log` |
| [`sbatch --array="1-${n}%3" 02_collapse.slurm`](../04/02_collapse.slurm) | 逐库，00_prepare | `collapsed/` | 2 / 40G / 01:00:00 | `collapse.%A_%a.log` |
| [`sbatch --array="1-${n}%3" 03_align.slurm`](../04/03_align.slurm) | 逐库，00_prepare | `shortstack/aligned/` | 16 / 48G / 03:00:00 | `ssmap.%A_%a.log` |
| [`sbatch 04_mirador.slurm`](../04/04_mirador.slurm) | 00_prepare 与本地 miRador | `mirador/all/run/` | 64 / 160G / 06:00:00 | `mr.%j.log` |
| [`sbatch 05_srnaminer.slurm`](../04/05_srnaminer.slurm) | 02_collapse 全部成功 | `srnaminer/all/run/` | 32 / 176G / 06:00:00 | `sr.%j.log` |
| [`sbatch 06_shortstack.slurm`](../04/06_shortstack.slurm) | 03_align 全部成功 | `shortstack/all/structure_check.tsv` | 24 / 92G / 06:00:00 | `ss.%j.log` |
| [`sbatch 07_collect.slurm`](../04/07_collect.slurm) | 四款原生结果和图件齐全 | `predictions/all/counts.tsv` | 1 / 4G / 00:30:00 | `collect.%j.log` |
| [`sbatch 08_compare.slurm`](../04/08_compare.slurm) | 全部待比较组合汇总成功 | `comparison/agreement.tsv` | 1 / 3G / 00:25:00 | `compare.%j.log` |
| [`sbatch 09_evidence.slurm`](../04/09_evidence.slurm) | 08_compare 和 03c 来源表 | `evidence/sequence_reads.tsv` | 1 / 4G / 00:40:00 | `evidence.%j.log` |

## 05 精确双臂与评分窗口

[05 模块手册](../05/README.md) · [Pixi 清单](../05/pixi.toml) · [锁文件](../05/pixi.lock)

前两行是两种模式，只选其一。`--reference` 需要本版 04 参考表。最后一行的历史目录仅作示例。

| 独立命令 | 何时运行 | 优先检查 | CPU / 内存 / 时限 | 日志 |
|---|---|---|---|---|
| [`sbatch 05a.slurm --reference`](../05/05a.slurm) | 四软件与参考均已完成 | `05a/sources.tsv` | 1 / 2G / 00:15:00 | `05a.%j.log` |
| [`sbatch 05a.slurm --prediction-only`](../05/05a.slurm) | 仅四软件，与上一行互斥 | `05a/sources.tsv` | 1 / 2G / 00:15:00 | `05a.%j.log` |
| [`sbatch 05b.slurm`](../05/05b.slurm) | 05a 来源、04 逐库读数和 03a | `05b/duplex.tsv` | 1 / 2G / 00:20:00 | `05b.%j.log` |
| [`sbatch 05c.slurm`](../05/05c.slurm) | 05b、原始前体与组装 | `05c/id_map.tsv` | 1 / 2G / 00:15:00 | `05c.%j.log` |
| [`sbatch compare_legacy.slurm ../baseline/05_consensus/results_v3`](../05/compare_legacy.slurm) | 可选，05c 后核查同输入历史结果 | `comparison/counts.tsv` | 1 / 2G / 00:10:00 | `compare.%j.log` |

## 06 加工证据与边界裁决

[06 模块手册](../06/README.md) · [Pixi 清单](../06/pixi.toml) · [锁文件](../06/pixi.lock)

反向对照可选。要将顺序敏感标记交给 07，须先完成 `order_check.slurm`。图件多时应根据图件重读速度单独增加时限。

| 独立命令 | 何时运行 | 优先检查 | CPU / 内存 / 时限 | 日志 |
|---|---|---|---|---|
| [`sbatch 06a.slurm`](../06/06a.slurm) | 05c 窗口、04 文库和逐库读段 | `06a/structure_check.tsv` | 12 / 32G / 04:00:00 | `06a.%j.log` |
| [`sbatch 06b.slurm`](../06/06b.slurm) | 06a 图件和评分、逐库 BAM | `06b/libraries.tsv` | 1 / 8G / 02:00:00 | `06b.%j.log` |
| [`sbatch 06c.slurm`](../06/06c.slurm) | 06b、05b 邻接关系、03b 成熟体 | `06c/duplex.tsv` | 1 / 4G / 00:40:00 | `06c.%j.log` |
| [`sbatch check_intervals.slurm`](../06/check_intervals.slurm) | 可选，06c 后检查定位区间 | `interval_check/` | 1 / 4G / 01:00:00 | `intervals.%j.log` |
| [`sbatch optional/order.slurm`](../06/optional/order.slurm) | 可选，06a 后按反方向独立评分 | `optional/order/structure_check.tsv` | 12 / 32G / 04:00:00 | `order.%j.log` |
| [`sbatch order_check.slurm`](../06/order_check.slurm) | 可选，06c 与反向作业均通过 | `order_check/windows.tsv` | 1 / 2G / 00:20:00 | `order_check.%j.log` |

## 07 非冗余定量与交付

[07 模块手册](../07/README.md) · [Pixi 清单](../07/pixi.toml) · [锁文件](../07/pixi.lock)

07b 生成总目录和双臂目录两套矩阵。07c 验收通过后，08 读取双臂目录的原始整数。可选 07d 要在 08a 之前准备好。

| 独立命令 | 何时运行 | 优先检查 | CPU / 内存 / 时限 | 日志 |
|---|---|---|---|---|
| [`sbatch 07a.slurm`](../07/07a.slurm) | 05a/b、06b/c，若做顺序对照应先完成 | `07a/sequence_evidence.tsv` | 1 / 2G / 00:15:00 | `07a.%j.log` |
| [`sbatch 07b.slurm`](../07/07b.slurm) | 07a、03c 计数和文库表 | `07b/counts_all.tsv` | 1 / 3G / 00:45:00 | `07b.%j.log` |
| [`sbatch 07c.slurm`](../07/07c.slurm) | 07a/b 与配套 05–06 表 | `07c/report.html` | 1 / 3G / 00:20:00 | `07c.%j.log` |
| [`sbatch 07d.slurm`](../07/07d.slurm) | 可选，07a 和 03a 登记的重复参考 | `07d/duplex.tsv` | 1 / 3G / 00:35:00 | `07d.%j.log` |

## 08 表达检验和稳定性

[08 模块手册](../08/README.md) · [Pixi 清单](../08/pixi.toml) · [锁文件](../08/pixi.lock)

08b 后如需更换参照，先运行 `pixi run --as-is Rscript --vanilla reference_sets.R` 登记方案。08f 的两项作业可以分开提交。希望评估 P1 时，在 09d 之前完成 08d、两项 08f 与 08g。

| 独立命令 | 何时运行 | 优先检查 | CPU / 内存 / 时限 | 日志 |
|---|---|---|---|---|
| [`sbatch 08a.slurm`](../08/08a.slurm) | 07a 双臂目录、07b 整数、07c 汇总 | `08a/eligibility.tsv` | 1 / 2G / 00:10:00 | `08a.%j.log` |
| [`sbatch 08b.slurm`](../08/08b.slurm) | 08a 样本、计数和层级 | `08b/size_factors.tsv` | 1 / 4G / 00:10:00 | `08b.%j.log` |
| [`sbatch 08c.slurm`](../08/08c.slurm) | 08b 后分层拟合 | `08c/all.tsv` | 1 / 5G / 00:20:00 | `08c.%j.log` |
| [`sbatch 08d.slurm`](../08/08d.slurm) | 08c 后，按需追加待留出组名 | `08d/all.tsv` | 1 / 6G / 00:30:00 | `08d.%j.log` |
| [`sbatch 08e.slurm`](../08/08e.slurm) | 08c 与 08d 均有结果 | `08e/stability.tsv` | 1 / 4G / 00:15:00 | `08e.%j.log` |
| [`sbatch 08f.slurm samples`](../08/08f.slurm) | 可选，08c 后逐一留出合格文库 | `08f_samples/all.tsv` | 1 / 6G / 00:40:00 | `08f.%j.log` |
| [`sbatch 08f.slurm references reference_sets.tsv`](../08/08f.slurm) | 可选，08c 与预设参照方案 | `08f_references/all.tsv` | 1 / 6G / 00:40:00 | `08f.%j.log` |
| [`sbatch 08g.slurm`](../08/08g.slurm) | 08d 和两项完整的 08f | `normalization/stability.tsv` | 1 / 6G / 00:15:00 | `08g.%j.log` |

## 09 候选靶标与逐比较关联

[09 模块手册](../09/README.md) · [Pixi 清单](../09/pixi.toml) · [锁文件](../09/pixi.lock)

按 [09 手册](../09/README.md#安装一次) 完成两项构建后，三项 09b 分别读取同一份 09a 查询和同一版本的转录本。

| 独立命令 | 何时运行 | 优先检查 | CPU / 内存 / 时限 | 日志 |
|---|---|---|---|---|
| [`sbatch 09a.slurm`](../09/09a.slurm) | 03a 主参考、07a 序列、08a 资格表 | `09a/summary.tsv` | 1 / 10G / 00:25:00 | `09a.%j.log` |
| [`sbatch 09b_targetfinder.slurm`](../09/09b_targetfinder.slurm) | 09a 完成，TargetFinder 环境 | `09b_targetfinder/targets.raw.tsv` | 16 / 64G / 04:00:00 | `09b_targetfinder.%j.log` |
| [`sbatch 09b_psrobot.slurm`](../09/09b_psrobot.slurm) | 09a 完成，psRobot 已构建 | `09b_psrobot/targets.raw.gTP` | 16 / 64G / 04:00:00 | `09b_psrobot.%j.log` |
| [`sbatch 09b_srnaminer.slurm`](../09/09b_srnaminer.slurm) | 09a 完成，固定版 FASTA36 已构建 | `09b_srnaminer/targets.raw.tsv` | 1 / 96G / 04:00:00 | `09b_srnaminer.%j.log` |
| [`sbatch 09c.slurm`](../09/09c.slurm) | 三项预测都已核实 | `09c/sites.tsv` | 1 / 12G / 00:30:00 | `09c.%j.log` |
| [`sbatch 09d.slurm`](../09/09d.slurm) | 09c 与 08c，评估 P1 时先完成 08g | `09d/pairs_by_contrast.tsv` | 1 / 4G / 00:15:00 | `09d.%j.log` |

## 10 降解组核验

[10 模块手册](../10/README.md) · [Pixi 清单](../10/pixi.toml) · [锁文件](../10/pixi.lock)

`A1` 为格式示例。将它替换成 `libraries.tsv` 的实际 `library` 值。每库独立执行 10a、10b、10c 和 10d。其余任务按批次执行。10c 须核对所有查询均在 19–24 nt。

| 独立命令 | 何时运行 | 优先检查 | CPU / 内存 / 时限 | 日志 |
|---|---|---|---|---|
| [`sbatch 10a.slurm A1`](../10/10a.slurm) | 逐库，已登记 FASTQ 和接头 | `10a/A1/summary.tsv` | 6 / 12G / 01:00:00 | `10a.%j.log` |
| [`sbatch 10a_multiqc.slurm`](../10/10a_multiqc.slurm) | 全部文库完成 10a | `10a_qc/multiqc_report.html` | 2 / 6G / 00:30:00 | `10aq.%j.log` |
| [`sbatch 10b_index.slurm`](../10/10b_index.slurm) | 09a 完整转录本，独立于 10a | `10b_index/` | 6 / 12G / 00:45:00 | `10bi.%j.log` |
| [`sbatch 10b.slurm A1`](../10/10b.slurm) | 逐库，10a 与 10b_index | `10b/A1/summary.tsv` | 8 / 16G / 01:30:00 | `10b.%j.log` |
| [`sbatch 10c.slurm A1`](../10/10c.slurm) | 逐库，10b、完整查询与 Workbench | `10c/A1/official/` | 16 / 128G / 02:00:00 | `10c.%j.log` |
| [`sbatch 10d.slurm A1`](../10/10d.slurm) | 逐库，所有 10c 和 09c 位点齐备 | `10d/A1/mapping.tsv` | 1 / 24G / 01:00:00 | `10d.%j.log` |
| [`sbatch 10e.slurm`](../10/10e.slurm) | 全批文库完成 10d | `10e/cleavage_sites.tsv` | 1 / 8G / 00:45:00 | `10e.%j.log` |

## 11 功能与网络

[11 模块手册](../11/README.md) · [Pixi 清单](../11/pixi.toml) · [锁文件](../11/pixi.lock)

先准备 `source/genes.tsv` 和 `source/terms.tsv`。可选的 `matched_mrna.tsv` 只有在材料、分组、比较方向和证据来源都可核对时才填写。

| 独立命令 | 何时运行 | 优先检查 | CPU / 内存 / 时限 | 日志 |
|---|---|---|---|---|
| [`sbatch 11a.slurm`](../11/11a.slurm) | 09a 转录本、09c 关系及基因与功能表 | `11a/coverage.tsv` | 1 / 4G / 00:15:00 | `11a.%j.log` |
| [`sbatch 11b.slurm`](../11/11b.slurm) | 11a、08a、09d、10e 及功能条目 | `11b/sets.tsv` | 1 / 8G / 00:30:00 | `11b.%j.log` |
| [`sbatch 11c.slurm`](../11/11c.slurm) | 11b 并回查同批 09d 和 10e | `11c/validation_priority.tsv` | 1 / 4G / 00:15:00 | `11c.%j.log` |

## 12 正式表与离线报告

[12 模块手册](../12/README.md) · [Pixi 清单](../12/pixi.toml) · [锁文件](../12/pixi.lock)

12b 会回读上游正式表和峰数据。确认网页与 12a 一致后方可脱离运行目录使用。实际 HTML、数据和日志应保存在私有项目中。

| 独立命令 | 何时运行 | 优先检查 | CPU / 内存 / 时限 | 日志 |
|---|---|---|---|---|
| [`sbatch 12a.slurm`](../12/12a.slurm) | 收齐同批 06–11 的正式表 | `12a/primary_pairs.tsv` | 1 / 6G / 00:20:00 | `12a.%j.log` |
| [`sbatch 12b.slurm`](../12/12b.slurm) | 12a、峰数据与模块汇总表 | `report.html` | 1 / 6G / 00:15:00 | `12b.%j.log` |

[返回首页](../README.md) · [小型测试](validation.md#复现小型测试)
