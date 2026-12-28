# Plant miRNA Pipeline · 植物 small RNA 分析流程

**v2.14.5 已冻结**　从单端 FASTQ 到非冗余 miRNA 表达矩阵、差异表达和候选靶标。提供配套降解组和功能注释后，可继续核查切割证据，构建调控网络并导出离线报告。

[下载冻结源码](https://github.com/zhongpengliu/plant-mirna-pipeline/archive/refs/tags/v2.14.5.tar.gz) · [技术路线](docs/route.md) · [输入与输出](docs/inputs-outputs.md) · [Pixi 与外部工具](docs/pixi.md) · [换物种与批次](docs/portability.md) · [验证方法](docs/validation.md) · [版本记录](CHANGELOG.md)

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

[高清 PNG](docs/overview.png) · [矢量图](docs/overview.svg) · [窄屏版](docs/overview-compact.svg) · [01–02 接头与结构](docs/adapter.svg) · [03–07 候选与定量](docs/workflow.svg) · [08–12 证据与优先级](docs/evidence.svg)

## 首次运行

每个项目使用新的工作目录。各模块单独安装环境、提交和验收，连线只表示数据依赖。无需预装全部软件。

**1　取得指定版本。** 下例创建 `plant-study`。目标已存在时换新目录。若已下载上方归档，可在归档所在目录执行 `mkdir plant-study && tar -xkzf plant-mirna-pipeline-2.14.5.tar.gz --strip-components=1 -C plant-study`，然后从第 2 步继续。

```bash
git clone --branch v2.14.5 --single-branch https://github.com/zhongpengliu/plant-mirna-pipeline.git plant-study
```

**2　准备预处理。** 以下从新克隆目录的上一级运行。先按 [Pixi 说明](docs/pixi.md) 确认登录和计算节点都能使用 Pixi。每行成功后再执行下一行。

```bash
cd plant-study/01-02
pixi install --locked -e mirna-qc
cp -n samples.example.tsv samples.tsv
cp -n library_profile.example.toml library_profile.toml
```

**3　填写真实输入。** 将 [samples.tsv 示例](01-02/samples.example.tsv) 全部替换为本批文库，每行一份生物文库，制表符分隔。`fastq` 只填文件名。在 [library_profile.toml](01-02/library_profile.example.toml) 中填写 `raw_dir`。接头和结构未知时保留 `auto`。已去接头、4N 和 UMI 需据实声明，见[判定规则](01-02/判定标准.md)。

**4　只提交 01a。** 单次提交后查看调度器状态、退出码、`logs/` 和 `01a_raw_qc/raw_qc_summary.tsv`。确认文库覆盖与输入一致，再按 [01–02 命令表](01-02/README.md) 逐步运行。

```bash
sbatch 01a_raw_qc.slurm
```

后续从各自模块目录提交。保留相邻目录、锁文件、日志和全部上游输入。作业失败时先定位原因，保留现场，在新目录修正后重做。已有输出不得直接覆盖。环境故障、文库未通过和已评估的零命中分别处理。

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

v2.14.5 基于 [v2.14.4](https://github.com/zhongpengliu/plant-mirna-pipeline/tree/v2.14.4)，修订 03b 的 Perl 启动方式、04 的多行 FASTA 读取、05a 的 miRador 编号对应及 miRDeep-P2 和 sRNAminer 的复现设置。沿用生物学评分、统计标准和 Pixi 锁文件。09b 保留原查询分批，使用固定种子的单工作线程 FASTA36。运行时间会增加，改变查询集合或排列仍可能影响临界匹配。按[复跑方法](docs/validation.md)分开核对实体和软件流水号。

仓库仅提供通用代码、模板、锁文件、说明、合成测试及[注明来源的工具与公共参考](01-02/tools/README.md)。原始数据、大型参考、真实配置、结果和运行环境由项目自行管理。离线 HTML 嵌入分析结果。旧版单入口见 [v2.3.6](https://github.com/zhongpengliu/plant-mirna-pipeline/tree/v2.3.6)，切勿混合不同版本的工作目录。
