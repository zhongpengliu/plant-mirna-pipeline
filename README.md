# Plant miRNA Pipeline · 植物 small RNA 分析流程

**[v2.14.8 · 冻结版](https://github.com/zhongpengliu/plant-mirna-pipeline/tree/v2.14.8)**　从单端 FASTQ 到非冗余 miRNA 表达矩阵、差异表达和候选靶标。提供配套降解组和功能注释后，可继续核查切割证据，构建调控网络并导出离线报告。

[首次运行](#首次运行) · [技术路线](docs/route.md) · [模块手册](#模块手册) · [输入与输出](docs/inputs-outputs.md) · [Pixi 与外部工具](docs/pixi.md) · [换物种与批次](docs/portability.md) · [验证方法](docs/validation.md) · [证据边界](docs/validation.md#判断一条调控关系) · [版本记录](CHANGELOG.md)

## 选定交付范围

| 目标 | 从哪里开始 | 最后验收 | 先打开 |
|---|---|---|---|
| 获得 Clean reads | [01–02](01-02/README.md) 样本表和建库配置 | 02c | `01-02/release.tsv` 的 PASS 行和 `clean_fastq` |
| 获得 miRNA 目录和表达矩阵 | 另备 [03a](03a/README.md) 组装与 GFF3、[03b](03b/README.md) 参考库、[04](04/README.md) 工具资源 | 07c | `07/07b/counts.tsv`、`07/07c/report.html` |
| 分析差异及预测靶标 | 确定 [08](08/README.md) 生物学重复和比较方向，选定 03a 主参考 | 09d | `08/08c/all.tsv`、`09/09c/sites.tsv`、`09/09d/pairs_by_contrast.tsv` |
| 验证切割、做富集和网络 | 另备 [10](10/README.md) 降解文库及 [11](11/README.md) 同版功能映射 | 12b | `12/12a/primary_pairs.tsv`、`12/report.html` |

适用 Linux x86-64、单端植物 small RNA 和 Slurm。08 支持单因素独立组设计，每组至少两个生物学重复。技术重复在录入前合并。配对、区组、多因素设计需另建模型。流程以 miRNA 为主，保留其他 small RNA 的来源线索，未覆盖完整 siRNA 分类或 UMI 定量。

> **先确认 UMI。** 若分子标识位于固定接头之后，普通剪切可能保留正确 RNA 却同时丢掉 UMI。使用带 UMI 的试剂盒时请先按说明提取并保存分子标识。已声明 UMI 的文库在本流程中隔离，自动检测无法排除未声明的 UMI。

## 技术路线

<picture>
  <source media="(max-width: 700px)" srcset="docs/overview-compact.svg">
  <img src="docs/overview.png" alt="01 至 12 的依赖和四个交付节点。独立读段验证接头，逐库验收。单列重复区间 GFF 与家族 FASTA。四款软件取候选并集，统计交集，miRScore 逐窗口验证，按完整序列计数。差异检验和靶标全查询分别汇合，再用降解组核验切点并汇总优先级。">
</picture>

[高清 PNG](docs/overview.png) · [矢量图](docs/overview.svg) · [窄屏版](docs/overview-compact.svg) · [01–02 接头与结构](docs/adapter.svg) · [03–07 候选与定量](docs/workflow.svg) · [结构图核验](docs/structure.svg) · [08–12 证据与优先级](docs/evidence.svg)

### 如何判断交付是否可靠

先核对 [01–12 的交接字段](docs/inputs-outputs.md)，尤其是样本、分组、参考版本和可用文库。输入矛盾时查看首个失败模块，保留原输出，在独立目录纠正。可选证据未提供时保留未评估标记。两次独立运行完成后，可在 12 中[对照交接表](docs/validation.md#两次完整运行的只读对照)。

`12/report.html` 首页列出各组降解库数、建库信息和靶基因表达的证据缺口。P1 和 P2 表示候选验证优先级。引用时一并给出比较方向、共享情况及敏感性结果，详见[证据说明](docs/validation.md#判断一条调控关系)。

## 首次运行

每个项目使用新的工作目录。各模块单独安装环境、提交和验收，连线只表示数据依赖。无需预装全部软件。

**1　固定版本。** 在新的项目位置任选一种方式取得源码。`plant-study` 须为新目录，已有项目请换名。每个项目单独使用一份源码，各模块保持原来的相对位置。

用 Git 取得指定标签，成功后 `git -C plant-study describe --tags --exact-match` 应显示 `v2.14.8`。

```bash
git clone --branch v2.14.8 --single-branch https://github.com/zhongpengliu/plant-mirna-pipeline.git plant-study
```

也可下载 [v2.14.8 源码归档](https://github.com/zhongpengliu/plant-mirna-pipeline/archive/refs/tags/v2.14.8.tar.gz)，在压缩包所在目录解压。

```bash
mkdir plant-study && tar -xkzf plant-mirna-pipeline-2.14.8.tar.gz --strip-components=1 -C plant-study
```

**2　准备预处理。** 以下从新目录的上一级运行。先按 [Pixi 说明](docs/pixi.md) 确认登录和计算节点都能使用 Pixi。每行成功后再执行下一行。

```bash
cd plant-study/01-02
pixi install --locked -e mirna-qc
cp -n samples.example.tsv samples.tsv
cp -n library_profile.example.toml library_profile.toml
```

**3　填写真实输入。** 将 [samples.tsv 示例](01-02/samples.example.tsv) 全部替换为本批文库，每行一份生物文库，制表符分隔。`fastq` 只填文件名。在 [library_profile.toml](01-02/library_profile.example.toml) 中填写 `raw_dir`。接头和结构未知时保留 `auto`。已去接头、4N 和 UMI 需据实声明，见[判定规则](01-02/判定标准.md)。

**4　只提交 01a。** 在 `01-02/` 运行下面一条命令，记下作业号。

```bash
sbatch 01a_raw_qc.slurm
```

**5　完成后核对。** 按[作业检查方法](docs/pixi.md#单步提交与失败处理)确认退出码和 `logs/`，再对照 `samples.tsv` 检查 `01a_raw_qc/raw_qc_summary.tsv`。每份文库都应有记录，异常原因可追溯。到这里仅完成原始质控，后续按 [01–02 命令表](01-02/README.md#单步运行) 分次提交。

开始新模块时，先按[输入清单](docs/inputs-outputs.md#新项目要填写的文件)准备文件，再进入该模块安装环境。初次部署可在独立副本中运行[小型测试](docs/validation.md#复现小型测试)。保留各步输入与日志。作业失败时保留原目录，定位原因后在新目录重做，避免用残缺文件继续分析。

## 模块手册

| 模块 | 本步解决的问题 | 核心软件或方法 |
|---|---|---|
| [01–02 预处理](01-02/README.md) | 独立读段预测和验证接头、逐库清洗、PASS 放行和 FAIL 隔离 | FastQC、SeqKit、MultiQC、DNApi、FindAdapt、Cutadapt |
| [03a 参考文件](03a/README.md) | 核对组装与基因 GFF3，另登记可选的重复区间和家族库 | SAMtools、Bowtie 1、gffread |
| [03b 参考库](03b/README.md) | 整理 miRBase、PmiREN、[Rfam](docs/rfam.md) 与本物种 tRNA、rRNA | tRNAscan-SE、Infernal、Barrnap |
| [03c 来源注释](03c/README.md) · [03d 可选诊断](03d/README.md) | 完整序列计数与多来源标注，按需核查跨类群信号 | Bowtie 1、Python、C++ |
| [04 候选发现](04/README.md) | 精确双臂取并集，交集只作统计 | ShortStack、miRador、miRDeep-P2、sRNAminer |
| [05 候选整合](05/README.md) | 区分成熟体序列、精确双臂、位点和前体窗口 | 按链和坐标核对全序列 |
| [06 加工验证](06/README.md) | 逐窗评分并核查结构图，按双臂整合逐库加工和定位证据 | miRScore、ViennaRNA、pysam |
| [07 定量](07/README.md) | 分开报告序列与位点证据，07d 可选注释重复家族 | 完整序列同向精确匹配 |
| [08 差异表达](08/README.md) · [稳定性](08/08f.md) | S1 为主，S2 分层补充。固定检验范围，比较参照与留出情景 | DESeq2、apeglm |
| [09 靶标预测](09/README.md) | 检出的 S1、S2 全查询，精确切点合票，标记共享候选 | TargetFinder、psRobot、sRNAminer |
| [10 降解组](10/README.md) | 逐库核对切割证据、标签多重比对和候选归属 | fastp、Bowtie 1、PAREsnip2 |
| [11 富集与网络](11/README.md) | 界定可评价背景、按基因去重、输出分级关系和网络 | SciPy、超几何检验、BH 校正 |
| [12 汇总](12/README.md) | 保留逐比较证据和跨比较去重结果，离线查看峰图 | Python、HTML、JavaScript |

## 关键分支和验收

- **01–02 文库放行**　A 提名接头，B 选定切点，C 用另一组读段验证。已去接头的声明路径跳过相应的预测与第一轮剪切。只有通过 02c 的文库进入后续分析，隔离后重新检查各组生物学重复数。
- **03–07 候选与定量**　[03a 配置](03a/reference.example.toml) 独立登记重复区间 GFF 和家族共识 FASTA，后者必须配套前者。04 按精确双臂取四款软件的**并集**，单软件候选保留，交集只用于统计。05 保留不同边界，06 用 miRScore 按窗口验证。07 同一完整序列在每库只计一份丰度。
- **08–09 两种范围**　08 以 S1 为正式检验集，S2 分开拟合。09a 查询所有实际检出的 S1 与 S2，包括未达差异检验丰度下限的序列。09d 才关联各比较的表达结果。首次运行 09 要[单独构建两个程序](09/README.md)。
- **10–12 切割与归属**　无降解组可在 09d 交付。10c 要求全部成熟体查询为 19–24 nt，清洗仍保留 18–30 nt。多转录本共享同一切割键时核对唯一支持量，多个成熟体可解释同一峰时保留竞争关系。仅在文库和注释齐备时继续到完整报告。

## 如何读优先级

| 级别 | 同一比较内的证据 |
|---|---|
| P1 | 重点差异 S1、精确 T1、强切割证据 E1、当前查询集合中的唯一解释，同时通过完整稳定性检查 |
| P2 | 其余获 E1 或 E2 支持的重点差异 S1/T1 关系，需结合共享切点与稳定性说明 |
| P3 | 缺少合格切割支持的重点差异 S1/T1 关系 |
| P4 | S2 或其他非主层重点差异关系，单独展示 |

评估 P1 须在 09d 前完成 08d、两项 08f 和 08g。重复数或参照不足时保留可评估范围。先读 [11 的逐比较表](11/README.md)，再看 [12 的跨比较汇总](12/README.md)。优先级用于安排后续验证，不能证明因果。

## 版本与使用边界

相对上一公开版 [v2.14.5](https://github.com/zhongpengliu/plant-mirna-pipeline/tree/v2.14.5)，本次合并两处绘图修订。生物学算法、评分参数、统计口径和 14 份 Pixi 锁文件保持不变。

| 检查位置 | 覆盖范围 | 查看结果 |
|---|---|---|
| [04 ShortStack](04/README.md#并发出图与独立复查) | 每个文库组合使用独立工作目录。出图后和汇总前核对 `MIRNA=Y` 的簇 | `04/shortstack/<组合>/structure_check.tsv` |
| [06 miRScore](06/README.md#结构图与覆盖图核验) | 按最终评分表绘制双臂，核对所有应出图窗口的结构图和覆盖图，包含有结构的 Fail 窗口 | `06/06a/structure_check.tsv`，详见[图件与分级路线](docs/structure.svg) |

图件异常会停止该步，保留原件查错。图件完整不代表候选通过评分。双臂图用橙色标 mSeq，蓝色标 msSeq，另标 5p 和 3p。06c 独立按文库投票判断优势臂。

09b 的 FASTA36 保留原查询分批，固定种子并用单工作线程。运行时间会增加，改变查询集合或排列仍可能影响临界匹配。按[复跑方法](docs/validation.md)分开核对实体和软件流水号。

仓库仅提供通用代码、模板、锁文件、说明、合成测试及[注明来源的工具与公共参考](01-02/tools/README.md)。原始数据、大型参考、真实配置、结果和运行环境由项目自行管理。离线 HTML 嵌入分析结果。旧版单入口见 [v2.3.6](https://github.com/zhongpengliu/plant-mirna-pipeline/tree/v2.3.6)，切勿混合不同版本的工作目录。
