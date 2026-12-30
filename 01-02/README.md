# 01–02　植物 small RNA 预处理

[作业与资源](../docs/jobs.md#01-02-文库质控与清洗) · [输入输出清单](../docs/inputs-outputs.md) · [Pixi 配置](pixi.toml) · [版本锁定](pixi.lock)

| 开始和交付 | 在 `01-02/` 目录操作 |
|---|---|
| 初次安装 | `pixi install --locked -e mirna-qc` |
| 输入 | 一行对应一份生物文库。准备 `samples.tsv`、`library_profile.toml` 和单端 FASTQ.gz，先验证文件与声明，再判断接头。 |
| 验收 | 核对 `release.tsv` 覆盖每份登记文库，逐库检查读数守恒。把原样本表、配置、放行表和 PASS 文件一起留给 03c、04 和 07。单库隔离不等于整批作业失败。 |

单端 FASTQ → DNApi 与 FindAdapt 提候选 → 独立读段选择切点并验证建库结构 → 两轮 Cutadapt → 逐条核验 → 自动放行或隔离。只做 01–02。

**先看 `release.tsv` 的 status 列。** PASS 对应 `Cleandata/` 下的相对软链接。FAIL 只保留原因与工作文件，clean_fastq 为短横线。下游只读取放行清单里的 PASS 路径。若有样本被隔离，后续分析需考虑重复数变化。

先确认每一步作业正常结束。若子进程被系统信号终止，01–02 的逐样本执行器会报告该错误并停止本步。查作业日志与计算环境，使用新目录重跑受影响步骤。不能按残留文件推断放行名单。普通的输入缺失、gzip 损坏和结构证据不足仍按样本处理。共享文件系统上的 FastQC 运行设置见 [Pixi 说明](../docs/pixi.md)。

## 输入与使用

在 `01-02/` 下执行 `cp -n library_profile.example.toml library_profile.toml` 和 `cp -n samples.example.tsv samples.tsv`。示例中的 A、B 是虚构组别。填写 `library_profile.toml` 中的 raw_dir 和 `samples.tsv`。文件名需唯一，每份为 gzip 压缩的四行单端 FASTQ，质量编码 Phred+33。每个样本、组内重复号和输入文件一一对应。

| 样本表字段 | 用途 |
|---|---|
| sample、group、replicate、fastq | 必填。fastq 填原始数据目录内的 .fq.gz 或 .fastq.gz 文件名 |
| library_mode、adapter_3p | 可选。空值使用项目默认值。未知时两项均为 auto |
| structure_source | 可选，平时留空。只限已指定普通模式与接头时填 `kit_manual` 或 `provider`，在参考稀少时提供独立结构依据，不能替代固定接头验证 |
| batch | 可选。同一建库批次内比较接头和命中率，只作记录 |

确认有双端各 4 个可舍弃碱基时指定 `fixed_adapter_4N`，仍须验证。明确已剪接头、无其他技术碱基时用 `adapter_removed`，adapter_3p 保持 auto。已知含 UMI 的文库填 `umi`，本版本会隔离。不能由长度或非零间隔单独判断 UMI。固定区之后未声明的 UMI 可能无法识别，普通剪切会丢失这些标识。

## 单步运行

下表按作业顺序排列。即使部分样本声明已去接头，也按表完成整批 01b 的记录和验收。该模式按声明处理，跳过该库的接头试切和第一轮剪切。`predictions.tsv` 和 `decisions.tsv` 仅覆盖进入预测的文库。按 `sample` 回查 `01b_validation/adapters.tsv` 和 `release.tsv` 的全批去向。仅在 02c 成功后交付。交接时核对 `release.tsv` 的 `sample`、`group`、`replicate` 和 `clean`，读取 `clean_fastq` 指向的文件。单独复制 `Cleandata/` 时需同时保留链接目标或导出实际 FASTQ。

先在 `01-02/` 执行 `pixi install --locked -e mirna-qc`。各行分别提交，一项结束后再运行下一项。已有输出目录时停止。资源见脚本头部，分区由集群默认或提交时指定。

| 步骤 | 命令 | 主要结果 |
|---|---|---|
| 01a 原始质控 | `sbatch 01a_raw_qc.slurm` | `01a_raw_qc/raw_qc_summary.tsv`、原始 MultiQC |
| 01b A 预测 | `sbatch 01b.slurm A` | `01b_prediction/predictions.tsv`、`candidates.tsv`，双工具原值和有效候选来源 |
| 01b B 选择 | `sbatch 01b.slurm B` | `01b_decision/decisions.tsv`，锁定唯一切点、接头与试切模式 |
| 01b C 确认 | `sbatch 01b.slurm C` | `01b_validation/adapters.tsv`、`trial.tsv`，独立验证结果和试切统计 |
| 02a 两轮清洗 | `sbatch 02a_clean.slurm` | `02a_clean/cleaning.tsv`，中间及最终工作文件 |
| 02b 清洗后质控 | `sbatch 02b_clean_qc.slurm` | `02b_clean_qc/qc_summary.tsv`、清洗后 MultiQC |
| 02c 核验与放行 | `sbatch 02c_retention.slurm` | `02c_retention/summary.tsv`、`release.tsv`、`Cleandata/` |

运行中保持样本表和配置不变。若需旧版对照，先完成下表中的可选比较。首次生成离线报告使用 `pixi run --as-is -e mirna-qc python -B scripts/02_report.py`。打开 `02_report/index.html` 查看。放行表列全部样本，汇总只计入 PASS。各步骤均不启动下一步。

**交给 [03c](../03c/README.md)、[03d](../03d/README.md) 和 [04](../04/README.md)**　保留 `samples.tsv` 和 `release.tsv`。下游按 `sample` 核对全体样本的 `group`、`replicate`，允许两表行序不同。缺行、重复、未知状态或放行文件错配时停止。只有 PASS 对应 `Cleandata/<sample>.clean.fq.gz`，可保留指向本样本 `02a_clean/cleandata` 的链接或导出同名实体文件。每库记录数须等于 `clean`。所有样本均未通过时停在 02。部分文库隔离时，按实际通过的组别和重复数核对实验设计。

这些检查能识别不一致的登记和链接。若上机前标签已交换，或同一份错误标签被一致沿用，仍需依靠独立样本记录或身份标记确认。

## 关键规则

- 01a 核对交付方 md5.txt（如有）、gzip、FASTQ 结构、Phred+33、SeqKit、FastQC 和样本计数。没有交付清单时不声称已验证交付一致性。
- **A 提候选。** 每样本按测序来源分层抽取最多 100 万条，互斥分为 A、B、C。A 上运行 DNApi 和 FindAdapt。前者从 k-mer 拼接接头，后者从保守成熟序列推断接头和间隔。日志有递归上限时剔除该工具的输出，仍可用另一工具或声明提出候选。
- **FindAdapt 重试达到上限。** `RECURSION_LIMIT` 表示该工具内部的参考子集重试未收敛。即使它返回成功并写出临时间隔，也不据此截短 RNA。保留原始 reads 和诊断日志，仍按同一套 B、C 标准判定。换物种要检查保守参考面板的覆盖，不能按样本名指定剪切量。
- **B 锁定方案。** 相同种子合并，错位候选分别检查 −2 至 +2 nt，只有唯一强支持的物理切点可用。确认起点后查公开库，锁定接头和试切方案。若固定区可信但结构未定，允许 C 只试切固定接头并继续取证。`probe_only` 不进入 02。
- **C 验证一次。** 只看已锁定的起点、固定序列和两端间隔，按原参数试切，不筛长度，不重选。普通自动模式要求 B、C 各有至少 30 条匹配、两种参考。两集均须在匹配读段和参考种类两个分母上严格过半支持 0/0，90% 只标记强支持。混合结构、去掉最高丰度参考后两集都有同一反证、声明冲突等情况隔离。[判定标准](判定标准.md) · [软件及参考来源](tools/README.md)
- 02a 使用 Cutadapt 5.2。第一轮 `-O 8 -e 0.1 -n 1 --discard-untrimmed`，允许 indels。第二轮按需先去双端 4N，再用 `-m 18 -M 30 --max-n 0 --max-aer 0.005`。不做末端质量剪切或 PCR 去重。
- 02b 运行 FastQC、SeqKit 和 MultiQC。02c 逐条核对原始、中间和最终序列、质量、顺序与去向，复算长度、N 与 AER。原始数须等于未命中、过短、过长、含 N、AER 超限和 clean 六类之和。工作目录 `02a_clean/cleandata` 可能含未通过验收的输出。
- PASS 表示预处理通过。结果未评价生物学重复、物种污染或全部 RNA 的天然末端。

## 可选诊断与回归

| 需求 | 使用方式 |
|---|---|
| FastQC 的 Per tile 图 | 默认关闭。在新批次 01a 前设置 `per_tile = true`，同时作用于 02b。图表只进入 FastQC、MultiQC 和模块明细 |
| 分 Run、Lane、Tile 和 Cycle 调查 | 01a 后单独运行 `sbatch optional/optional_tiles.slurm`，只写 `optional_tiles/` |
| 额外关注某一位 | 首次提交 02c 时增加参数，例如 `sbatch 02c_retention.slurm --focus-cycle 17`。只影响统计 |
| 与同格式基线对照 | 仅适用于两版均放行的同批普通固定接头样本。02c 后运行 `sbatch optional/compare.slurm ../baseline/01-02`，再首次生成报告时加 `--compare`。放行对照和新版新增字段见 `02_compare/decisions.tsv` 与 `differences.tsv` |

测试前先复制上述配置模板，测试无需真实 FASTQ。单元测试用 `pixi run --as-is -e mirna-qc python -B -m unittest discover -s tests -t . -v`。在 6 核计算节点用同一环境运行 `python -B tests/check_mixed.py`，可验证合成异常样本的隔离和防覆盖行为。执行 `python -B tests/check_split.py` 可查看每个样本的分集数量与 ID 重复数。另见[合成文库和逐条真值核验](../docs/validation.md#合成文库和逐条真值核验)。跨版本比较时新增加的结构证据列需单独列出，旧工具的全表比较会将表头变化计作差异。若旧版未清洗，记作未评估，不能把缺失的 clean 当作零。

[返回总览](../README.md) · [输入与输出](../docs/inputs-outputs.md) · [Pixi 环境](../docs/pixi.md)
