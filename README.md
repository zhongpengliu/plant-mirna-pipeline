# Plant miRNA Pipeline · 植物 small RNA 分析流程

**[v2.14.4 · 冻结版](https://github.com/zhongpengliu/plant-mirna-pipeline/tree/v2.14.4)**　从单端 small RNA FASTQ 出发，获得通过质控的读段、非冗余 miRNA 表达矩阵、差异表达和候选靶标。有配套降解组和功能注释时，可进一步交付切割证据、富集结果、调控网络及离线报告。

[下载 v2.14.4 源码](https://github.com/zhongpengliu/plant-mirna-pipeline/archive/refs/tags/v2.14.4.tar.gz) · [01–02 接头与建库判断](01-02/判定标准.md) · [新项目接入](docs/portability.md) · [输入与输出](docs/inputs-outputs.md) · [Pixi 环境](docs/pixi.md) · [测试范围](docs/validation.md) · [版本记录](CHANGELOG.md)

## 技术路线

<picture>
  <source media="(max-width: 700px)" srcset="docs/overview-compact.svg">
  <img src="docs/overview.png" alt="植物 small RNA 01–12。A 提名固定接头，B 锁定切点，C 独立核验。逐库放行或隔离。重复区间 GFF 与家族 FASTA 单列。四软件候选取并集，交集只作统计。按双臂整合后用 miRScore 逐窗口验证，再定量、分析差异和预测靶标。有配套证据时继续至离线报告。">
</picture>

[高清 PNG](docs/overview.png) · [矢量 SVG](docs/overview.svg) · [窄屏版](docs/overview-compact.svg) · [01–02 接头与结构详图](docs/adapter.svg) · [03–07 候选整合详图](docs/workflow.svg) · [模块依赖与运行顺序](docs/route.md)

- **接头与结构**　原始文库的 A、B、C 集按记录互斥。A 提名，B 锁定唯一切点，C 只验证。自动普通模式要求 B、C 各自在有效读段和匹配参考种类中都有过半数支持双端零间隔。90% 仅标记强支持。混合结构和高丰度参考反证另查。详见[预处理路线](docs/route.md#接头与结构)。
- **参考输入**　在 [03a 配置](03a/reference.example.toml) 中单列重复序列与转座子区间 GFF（`te`）和家族共识 FASTA（`repeat_families`）。GFF 提供坐标，可以单用。FASTA 需配套 GFF，供可选的 07d 按家族 ID 补充分类。两者均不参与预先删读段。
- **候选发现**　ShortStack、miRador、miRDeep-P2 和 sRNAminer 独立预测。04 按精确双臂取**并集**，保留单软件候选。两两交集与四者交集只用于比较，详见 [04 统计表](04/README.md#如何读比较表)。
- **验证与定量**　05 保留不同剪切边界，06 用 miRScore 对可提交的前体窗口逐一评分，结合逐库加工和定位证据分级。07 按完整序列计数，同一序列来自多个位点也只计一份。

## 从哪里开始

| 想获得的结果 | 做到哪一步 | 先打开 |
|---|---|---|
| 通过技术质控的 Clean reads | 02c | `01-02/release.tsv` |
| 候选 miRNA 和整数计数矩阵 | 07c | `07/07c/report.html`、`07/07b/counts.tsv` |
| 差异表达和预测靶标 | 09d | `08/08c/all.tsv`、`09/09c/sites.tsv`、`09/09d/pairs_by_contrast.tsv` |
| 降解组、功能富集和调控网络 | 12b | `12/report.html`、`12/12a/primary_pairs.tsv` |

适用 **Linux x86-64、单端植物 small RNA**。清洗可独立使用。候选发现需要核基因组，完整路线还需同版 GFF3 与参考库。08 适用于单因素独立组设计，每组至少两个生物学重复。技术重复先按文库处理。配对、区组、多因素设计需要另建模型。流程以 miRNA 为主，保留其他 small RNA 的来源线索，不做完整的 siRNA 分类。

## 第一次使用

每个项目使用一份空白副本。取得 v2.14.4 源码包后，在 Linux 上进入压缩包所在目录，按实际文件名解压。若目录已存在或解压失败，立即停止。已有干净源码副本时，直接进入其中的 `01-02/`。

```bash
mkdir plant-study && tar -xzf plant-mirna-pipeline-2.14.4.tar.gz --strip-components=1 -C plant-study
cd plant-study/01-02
pixi install --locked -e mirna-qc
cp -n library_profile.example.toml library_profile.toml
cp -n samples.example.tsv samples.tsv
```

1. 填写 `samples.tsv`，每份生物文库一行。将压缩 FASTQ 放入 `01-02/rawdata/`，或在 `library_profile.toml` 改 `raw_dir`。未知接头与结构可用 `auto`。已确认的双端随机碱基、UMI 或已去接头数据须按[文库模式](01-02/README.md#输入与使用)声明。固定接头之后的 UMI 可能无法从序列自动识别。降解组文库使用独立样本表与接头。
2. 在 `01-02/` 单独提交 `sbatch 01a_raw_qc.slurm`。任务结束后查看 `logs/` 与 `01a_raw_qc/raw_qc_summary.tsv`。随后按 [01–02 单步说明](01-02/README.md) 进行接头预测、验证和清洗。
3. 在每个模块目录安装该模块的锁定环境，再单独提交需要的步骤。每步做完即停。已有输出时请改用新的运行目录，保留旧文件。Slurm 分区按集群配置，资源需求见脚本头部。

**正式计算前请看 [Pixi 和外部依赖](docs/pixi.md)。** 04、09、10 各有额外资源。08 应实际加载 DESeq2 和 apeglm。若只需清洗，不必预装后续环境。

## 模块手册

| 模块 | 本步解决的问题 | 核心软件或方法 |
|---|---|---|
| [01–02 预处理](01-02/README.md) | 独立读段预测和验证接头、逐库清洗、PASS 放行和 FAIL 隔离 | FastQC、SeqKit、MultiQC、DNApi、FindAdapt、Cutadapt |
| [03a 参考文件](03a/README.md) | 核对组装与基因 GFF3，另登记可选的重复区间和家族库 | SAMtools、Bowtie 1、gffread |
| [03b 参考库](03b/README.md) | 整理 miRBase、PmiREN、[Rfam](docs/rfam.md) 与本物种 tRNA、rRNA | tRNAscan-SE、Infernal、Barrnap |
| [03c 来源注释](03c/README.md) · [03d 可选诊断](03d/README.md) | 完整序列计数与多来源标注，按需核查跨类群信号 | Bowtie 1、Python、C++ |
| [04 候选发现](04/README.md) | 精确双臂取并集，交集只作统计 | ShortStack、miRador、miRDeep-P2、sRNAminer |
| [05 候选整合](05/README.md) | 区分成熟体序列、精确双臂、位点和前体窗口 | 按链和坐标核对全序列 |
| [06 加工验证](06/README.md) | 按前体窗口评分，按双臂整合逐库加工和定位证据 | miRScore、ViennaRNA、pysam |
| [07 定量](07/README.md) | 分开报告序列与位点证据，07d 可选注释重复家族 | 完整序列同向精确匹配 |
| [08 差异表达](08/README.md) · [稳定性](08/08f.md) | S1 为主，S2 分层补充。固定检验范围，比较参照与留出情景 | DESeq2、apeglm |
| [09 靶标预测](09/README.md) | 检出的 S1、S2 全查询，精确切点合票，标记共享候选 | TargetFinder、psRobot、sRNAminer |
| [10 降解组](10/README.md) | 逐库核对切割证据、标签多重比对和候选归属 | fastp、Bowtie 1、PAREsnip2 |
| [11 富集与网络](11/README.md) | 界定可评价背景、按基因去重、输出分级关系和网络 | SciPy、超几何检验、BH 校正 |
| [12 汇总](12/README.md) | 保留逐比较证据和跨比较去重结果，离线查看峰图 | Python、HTML、JavaScript |

## 复跑与文件兼容

- 同批复跑请分设项目目录，使用相同的原始输入、参考版本和工具依赖。重新构建索引，按序列、坐标及切割键核对两次运行，勿只比较行数或依赖流水编号。参见[验证说明](docs/validation.md)。
- 03a 要求 GFF3 的 CDS 阅读框和外显子区间符合格式。04 汇总时 ShortStack 的 FASTA 每条记录需用单行序列。05a 解析 miRador 时，前体名称须与最终候选名一致。如需适配，请保留原始文件，另存符合要求的输入，核对每条记录及名称映射后再使用。无法唯一对应时停止。见[输入检查](docs/route.md#外部输入兼容性)。

## 怎样解读优先级

- **P1** 要求同一比较下的差异 S1、精确 T1、强切割证据 E1、当前查询范围内唯一候选，以及完整的标准化与样本留出稳定性。需要在 09d 之前完成 08d、08f 和 08g。
- **P2** 是其他有 E1 或 E2 支持的差异 S1/T1 关系。共享切点和稳定性不足均可能使关系停留在这一层。
- **P3** 保留缺少明确切割支持的差异 S1/T1。**P4** 单列 S2 或其他非主层差异关系。预测、降解峰与富集结果只能支持候选排序，不能确立因果。

没有降解组可以在 09 停止。10c 限定成熟体查询为 19–24 nt，超出时停止。常规清洗的 18–30 nt 保留范围不受影响。已知 UMI 文库需按试剂盒单独处理。

## 版本与数据边界

v2.14.4 基于 [v2.14.3](https://github.com/zhongpengliu/plant-mirna-pipeline/tree/v2.14.3) 更新 01b 的建库结构判定及对应说明。固定接头与额外技术碱基分开验证。默认自动模式用两份互斥读段分别核实匹配读段和参考种类的多数，并检查混合结构与高丰度参考的影响。固定接头切点门槛、02 清洗与放行参数、环境锁和 03–12 均不变。旧版 `workflow.sh` 入口及其配置保留在 [v2.3.6 标签](https://github.com/zhongpengliu/plant-mirna-pipeline/tree/v2.3.6)。新旧运行目录不可混用。

仓库仅含程序、配置示例、测试、文档、环境锁文件和注明来源的小型公共参考。FASTQ、基因组、真实样本表、计算结果和第三方安装目录均由使用者本地管理。离线 HTML 内嵌数据，分享时请按真实分析结果处理。第三方软件与材料保留各自的许可，见 [工具与参考来源](01-02/tools/README.md)。
