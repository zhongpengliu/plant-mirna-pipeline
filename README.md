# Plant miRNA Pipeline · 植物 small RNA 分析流程

**[v2.15.2 冻结版](https://github.com/zhongpengliu/plant-mirna-pipeline/tree/v2.15.2)**　从单端 small RNA FASTQ 出发，按完整序列定量 miRNA，再结合差异表达、靶标预测与降解组证据，生成可追溯的候选调控关系。

[首次运行](#首次运行) · [技术路线](#技术路线) · [模块手册](#模块手册) · [输入输出](docs/inputs-outputs.md) · [Pixi 环境](docs/pixi.md) · [作业索引](docs/jobs.md) · [换物种](docs/portability.md) · [验证范围](docs/validation.md) · [更新记录](CHANGELOG.md)

适用于 **Linux x86-64、Pixi 和 Slurm**。每个模块独立安装，每次只提交一个步骤。箭头表示文件依赖，脚本完成后停止。可按现有材料选择交付范围。

| 需要的结果 | 还需准备什么 | 从哪里查看 |
|---|---|---|
| 清洗后的单端读段 | 原始 FASTQ、样本表和建库信息 | 02c 的 `01-02/release.tsv`，只取 PASS 行的 `clean_fastq` |
| miRNA 目录和表达矩阵 | 核组装及索引、植物 miRNA 与其他 RNA 参考、预测工具 | `07/07c/report.html` 和 `07/07b/counts_all.tsv` |
| 差异表达与候选靶标 | 独立生物学重复、比较方向。靶标预测另需同版基因 GFF3 和完整转录本 | `08/08c/all.tsv` 和 `09/09d/pairs_by_contrast.tsv` |
| 切割证据、富集、网络与报告 | 配套降解文库、Workbench 及同版功能映射 | `12/12a/primary_pairs.tsv` 和本地 `12/report.html` |

> **验证范围**　v2.15.2 的真实跨物种回归覆盖 04–07，核对了参考范围、排序、边界、计数与报告。本版本同时提供 01–12 的源码和逐步说明。扩展目录进入 08–12 后的真实生物学结果尚未重新验证。详见[本版验收说明](docs/validation.md#v2152-跨物种回归)。

## 首次运行

**1　取得冻结版。** 在新的项目位置运行，`plant-study` 应为不存在的目录。也可[下载源码压缩包](https://github.com/zhongpengliu/plant-mirna-pipeline/archive/refs/tags/v2.15.2.tar.gz)，解压后保留各模块的相对位置。

```bash
git clone --branch v2.15.2 --single-branch https://github.com/zhongpengliu/plant-mirna-pipeline.git plant-study
cd plant-study/01-02
```

**2　安装第一个环境。** 登录节点与计算节点都要能找到 Pixi。每个目录有自己的清单和锁文件，项目根目录不执行安装。见[软件版本与外部资源](docs/pixi.md)。

```bash
pixi install --locked -e mirna-qc
cp -n samples.example.tsv samples.tsv
cp -n library_profile.example.toml library_profile.toml
```

**3　按文库填写。** 用自己的记录替换 [samples.tsv 示例](01-02/samples.example.tsv)，每份生物文库一行。将 [library_profile.toml](01-02/library_profile.example.toml) 的 `raw_dir` 指向本批原始数据目录。未知接头和结构保留 `auto`。已去接头、确认的双端 4N 或含 UMI 时，按[建库规则](01-02/判定标准.md)声明。未声明的 UMI 可能被剪掉，需事先明确是否需要提取保存。

**4　只提交 01a。**

```bash
sbatch 01a_raw_qc.slurm
```

先按[作业检查方法](docs/pixi.md#单步提交与失败处理)核对状态、退出码和 `logs/`，再查 `01a_raw_qc/raw_qc_summary.tsv` 是否覆盖样本表。下一步从 [01b 的 A 集](01-02/README.md#单步运行)开始。已有工作目录和失败日志要保留，重做时换新目录。

## 技术路线

<picture>
  <source media="(max-width: 700px)" srcset="docs/overview-compact.svg">
  <img src="docs/overview.png" alt="植物 small RNA 01 至 12 技术路线。独立验证接头，逐库放行。四软件取并集，与所选参考提名汇合。miRScore 逐窗验证后按完整序列计数。表达和靶标在 09d 连接，配套降解组验证切割，再做富集与网络。">
</picture>

[矢量总图](docs/overview.svg) · [高清 PNG](docs/overview.png) · [窄屏版](docs/overview-compact.svg) · [按步骤查看依赖图](docs/route.md)

| 需要核对的问题 | 入口 |
|---|---|
| 未知接头如何验证，异常库如何隔离 | [01–02 文库判定](docs/adapter.svg) |
| 参考提名、四软件并集、交集和重复注释如何衔接 | [03–07 候选路径](docs/workflow.svg) |
| 如何区分图件有效、评分通过和独立的定位支持 | [图件与证据分级](docs/structure.svg) |
| 哪些切割峰可归属，怎样安排后续实验 | [08–12 调控证据](docs/evidence.svg) |

## 模块手册

先看[要填写的文件](docs/inputs-outputs.md#新项目要填写的文件)，再从对应模块打开单步命令。跨模块连接时核对样本、学名、参考版本与统计单位。

| 模块 | 主要输入与处理 | 核查输出 |
|---|---|---|
| [01–02 预处理](01-02/README.md) | FastQC、SeqKit、MultiQC。DNApi 与 FindAdapt 提名，独立读段选定和验证边界，Cutadapt 两轮处理 | `release.tsv`，隔离后重新核对各组重复数 |
| [03a 组装与注释](03a/README.md) | 核基因组和基因 GFF3。可另填重复区间 GFF 和配套家族共识 FASTA | `01_genome/`、`02_compare/`，选定 `main_reference.tsv` |
| [03b 参考库](03b/README.md) | miRBase、PmiREN、[Rfam](docs/rfam.md) 与本物种 tRNA、rRNA | `check/databases.tsv` 与 `check/shared.tsv` |
| [03c 来源标注](03c/README.md) | 对全部 PASS 文库计数，保留多位置和多类来源 | `counts/counts.tsv`、`annotation/sources.tsv.gz` |
| [03d 可选诊断](03d/README.md) | 结合读段头、完整 miRBase 和 03c 结果排查跨类群信号 | `comparison/rates.tsv`，不改变 04 输入 |
| [04 候选发现](04/README.md) | ShortStack、miRador、miRDeep-P2、sRNAminer 独立预测。所选参考可并行提名 | `comparison/duplex.tsv`、`reference/scope.tsv` 和 `reference/models.tsv` |
| [05 候选整合](05/README.md) | 核对来源，按精确双臂去重，保留多前体和不同边界 | `05b/relations.tsv`、`05c/id_map.tsv` |
| [06 验证与分级](06/README.md) | miRScore 逐窗口评分，逐库核查双臂加工和定位证据 | `06a/structure_check.tsv`、`06c/duplex.tsv` |
| [07 非冗余定量](07/README.md) | 以完整序列取一次 03c 读数，独立保留位点及可选重复注释 | `07a/sequence_evidence.tsv`、`07b/`、`07c/boundary.tsv` |
| [08 差异表达](08/README.md) | S1 正式、S2 补充。DESeq2、apeglm 与[稳定性核查](08/08f.md) | `08c/all.tsv`、可选 `normalization/stability.tsv` |
| [09 靶标预测](09/README.md) | 检出的 S1、S2 与完整转录本。TargetFinder、psRobot、sRNAminer 按精确切点合票 | `09c/sites.tsv`、`09d/pairs_by_contrast.tsv` |
| [10 降解证据](10/README.md) | fastp、Bowtie 和 PAREsnip2，分开处理多位置标签与共享切点 | `10e/cleavage_sites.tsv` 和 `10e/cleavage_candidates.tsv` |
| [11 功能与网络](11/README.md) | 按基因去重，定义富集背景，以同一比较内的证据分级 | `11b/enrichment_results.tsv`、`11c/validation_priority.tsv` |
| [12 最终交付](12/README.md) | 按序列和基因跨比较去重，保留每个比较、文库和切点的明细 | `12a/` 正式表与 `report.html` |

## 关键分支和验收

- **04–05 的两条路径。** 四软件完整双臂取并集，单软件候选保留，交集只作统计。在 04 准备好输入、03c 证据和 06 环境后，可另交 `sbatch 00_reference.slurm`。默认采用目标物种的完整学名，亚种用 `reference_subspecies` 明确列出，`reference_sources` 限定参考提名来源。两路都完成后在 05 运行 `sbatch 05a.slurm --reference`。仅做四软件时选 `--prediction-only`。
- **06–07 的证据和计数。** 相邻模型按直接关系比较，链式组不把远端自动连为竞争者。位置、参考来源和前体窗口不会产生额外丰度。图件核验与 miRScore 评分独立记录。
- **07–08 的两个目录。** `counts_all.tsv` 额外保留可测但没有双臂的参考成熟体，序列等级为 NA。08a 读取的是 `07/07b/counts.tsv`、`07/07a/mirna_sequences.tsv` 和 `07/07c/summary.tsv`。RPM 仅供展示。
- **08–09 的比较范围。** 08 适用至少两个独立组、每组至少两个生物学重复的单因素设计。配对或批次效应需另建模型。09a 查询检出的 S1、S2，包括未达差异预过滤阈值者，09d 再接入表达证据。首次部署须单独完成 [09 的两个外部构建](09/README.md#安装一次)。
- **10–12 的材料要求。** 没有配套降解组时可停在 09d。10c 要求整个查询集为 19–24 nt，不能为了运行而静默删去其他长度。11 和 12 需要功能注释。多条成熟体可解释同一峰时保留竞争关系，峰高不重复累计。

## 如何读优先级

| 级别 | 同一比较内的证据 |
|---|---|
| P1 | 重点差异 S1、精确 T1、强切割证据 E1、当前查询集合中的唯一解释，同时通过完整稳定性检查 |
| P2 | 其余获 E1 或 E2 支持的重点差异 S1/T1 关系，需结合共享切点与稳定性说明 |
| P3 | 缺少合格切割支持的重点差异 S1/T1 关系 |
| P4 | S2 或其他非主层重点差异关系，单独展示 |

评估 P1 须在 09d 前完成 08d、两项 08f 和 08g。重复数或参照不足时保留可评估范围。先读 [11 的逐比较表](11/README.md)，再看 [12 的跨比较汇总](12/README.md)。优先级用于安排后续验证，不能证明因果。

## 版本与使用边界

从 v2.14.8、v2.15.0 或 v2.15.1 迁移时，另建工作目录。若 01–03 输入和配置完全一致，可只读引用。按 [04](04/README.md) 重跑 miRDeep-P2、参考分支与汇总，再完成新版 05。其他三款原生预测仅在输入、配置和软件均匹配时复用。不要混用旧版参考表。

逐项核对 05c 的双臂、窗口序列、编号表和 06a 的文库、FASTQ、评分环境。任何一项变化都要重新评分。06c 沿用 v2.15.1 的[直接邻居规则](06/README.md#06c-边界裁决)。完成 07 后核对 [边界清单和计数](07/README.md#06c-边界证据交接)，跨批次比较方法见[验证说明](docs/validation.md)。

| 检查位置 | 覆盖范围 | 查看结果 |
|---|---|---|
| [04 ShortStack](04/README.md#并发出图与独立复查) | 每个文库组合使用独立工作目录。出图后和汇总前核对 `MIRNA=Y` 的簇 | `04/shortstack/<组合>/structure_check.tsv` |
| [06 miRScore](06/README.md#结构图与覆盖图核验) | 按最终评分表绘制双臂，核对所有应出图窗口的结构图和覆盖图，包含有结构的 Fail 窗口 | `06/06a/structure_check.tsv`，详见[图件与分级路线](docs/structure.svg) |

图件异常会停止该步，保留原件查错。图件完整不代表候选通过评分。双臂图用橙色标 mSeq，蓝色标 msSeq，另标 5p 和 3p。06c 独立按文库投票判断优势臂。

09b 的 FASTA36 保留原查询分批，固定种子并用单工作线程。运行时间会增加，改变查询集合或排列仍可能影响临界匹配。按[复跑方法](docs/validation.md)分开核对实体和软件流水号。

仓库仅提供通用代码、模板、锁文件、说明、合成测试及[注明来源的工具与公共参考](01-02/tools/README.md)。原始数据、大型参考、真实配置、结果和运行环境由项目自行管理。离线 HTML 嵌入分析结果。旧版单入口见 [v2.3.6](https://github.com/zhongpengliu/plant-mirna-pipeline/tree/v2.3.6)，切勿混合不同版本的工作目录。
