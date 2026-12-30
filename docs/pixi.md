# 在 Linux 上使用 Pixi

每个模块目录是独立的 Pixi 工作区。01 与 02 共用 `01-02/`，03a 至 03d 各自独立。请保留相邻目录、脚本、锁文件和 `logs/`。本版本只有 `linux-64` 锁文件，测试环境为 Linux x86-64、Pixi 0.82.0。其他平台需另行验证。

从[版本说明](../README.md#首次运行)取得源码。04、05 和 07 工作区标记为 2.15.2，06 沿用 2.15.1，其他工作区保留原版本号。所有依赖仍由原来的锁文件确定。参考分支从 04 调用 `pixi run --manifest-path ../06/pixi.toml --as-is`，需提前在 06 下独立执行 `pixi install --locked`，无需提前运行评分。清单以外的工具见[外部资源表](#需要另外准备的资源)。

04 的 `07_collect.slurm` 会复核 ShortStack 图件。即便只复用原生预测，也要在 04 准备 `mirna-shortstack` 中锁定的 Ghostscript。miRDeep-P2 需要 GNU sort、awk、patch。排序语言环境只在此任务中设置，提交终端无需切换语言。旧版 06a 的分数仅在窗口、样本、参数、软件完全一致时才能作为回归输入。

## 安装和检查

**从第一个需要的模块开始。** [作业索引](jobs.md) 列出每个目录的单独命令、默认资源与日志。先进入模块目录，再核对 `pwd` 指向的工作区。不要复制另一项目的 `.pixi/`，也不要依赖当前终端激活的其他环境。项目目录需允许写入。

按 [Pixi 安装说明](https://pixi.prefix.dev/latest/installation/) 安装。提交 Slurm 前用 `command -v pixi` 和 `pixi --version` 确认当前终端和计算节点都能找到同一份可执行文件。如果 Pixi 安装在用户默认目录，可在提交前运行 `export PATH="$HOME/.pixi/bin:$PATH"`。请使用能让登录节点和计算节点共同访问的工作目录。

初次只运行 01a 时只装 `mirna-qc`。每个目录分别执行下面与之对应的命令，不需要根目录统一求解。

| 所在目录 | 首次安装 | 执行环境 |
|---|---|---|
| `01-02/` | `pixi install --locked -e mirna-qc` | `mirna-qc`，含 FastQC、MultiQC、SeqKit、Cutadapt |
| `03a/`、`03b/`、`03c/`、`03d/` | 在每个所需目录内各执行 `pixi install --locked` | 默认环境。依次提供基因组工具、ncRNA 搜索、Bowtie 及 C++、可选来源诊断 |
| `04/` | `pixi install --locked --all` | `mirna-core`、`mirna-shortstack`、`mirna-mirador`、`mirna-mirdp2`、`mirna-srnaminer` |
| `05/`、`06/`、`07/` | 在各目录内分别执行 `pixi install --locked` | 05、07 用 Python 标准库。06 包含 miRScore、Bowtie、ViennaRNA、SAMtools、pysam、strucVis 和 Ghostscript |
| `08/` | `pixi install --locked` | R、DESeq2、apeglm、ggplot2、pheatmap。运行下方加载检查 |
| `09/` | `pixi install --locked --all` | 默认 Python，另有 `mirna-targetfinder`、`mirna-psrobot`、`mirna-srnaminer` |
| `10/` | `pixi install --locked --all` | 默认 Python、Java 8、Bowtie、ViennaRNA。`qc` 提供 fastp、FastQC、MultiQC |
| `11/`、`12/` | 在各目录内分别执行 `pixi install --locked` | 11 用 Python 和 SciPy，12 用 Python 标准库 |

[`install --locked`](https://pixi.prefix.dev/latest/reference/cli/pixi/install/) 检查清单与锁文件是否匹配。缓存完整时可加 `--offline`，缺包时需先配置可用的下载源。脚本使用 [`run --as-is`](https://pixi.prefix.dev/latest/reference/cli/pixi/run/) 运行已安装环境，避免计算节点重新求解。不要在已完成的项目里更新锁文件。04 的部分程序从模块下 `.pixi/envs/` 定位安装文件，请使用默认环境目录布局。

### 跨目录依赖

| 调用位置 | 预先准备 | 单独确认 |
|---|---|---|
| 01–02 | 在 `01-02/` 安装 `mirna-qc` | 同目录运行 `pixi run --as-is -e mirna-qc cutadapt --version` |
| 04 参考提名 | 在 `06/` 安装默认环境，在 `04/` 提交 `00_reference.slurm` | 在 04 单独运行 `pixi run --manifest-path ../06/pixi.toml --as-is RNAfold --version` |
| 04 预测汇总 | 保留 `mirna-core` 和 `mirna-shortstack` | 在 04 运行 `pixi run --as-is -e mirna-shortstack gs --version` |
| 08 表达 | 准备 R 和实际可加载的数据包 | 运行下方 [R 加载检查](#08-的-r-依赖) |
| 09 三工具 | [两个外部程序](../09/README.md#安装一次) 在 09 本地分别构建 | 检查 `psrobot/psRobot_tar` 与 `fasta36/bin/fasta36` 的可执行权限 |
| 10 降解组 | [Workbench 资源目录](../10/README.md#准备) 由 `workbench.txt` 指定 | 在 10 运行 `pixi run --as-is java -version` 核对默认 Java，再用 `pixi run --as-is -e qc fastp --version` 检查质控环境 |

04 在 `mirna-core` 中运行检查脚本，直接使用本模块 `.pixi/envs/mirna-shortstack/bin/gs` 解码和渲染。运行 `pixi run --as-is -e mirna-shortstack gs --version` 可确认锁定的 Ghostscript 10.08.0。应保留默认的项目内 Pixi 环境布局。无需给操作系统另装 PDF 工具。跨版本更换 PDF 后端或绘图工具时，要用真实的正常图、错配图及空白图重新验证解析。

### 检查绘图工具

在 `06/` 完成默认环境安装后，分别执行下列命令。应读到 ViennaRNA 2.8.0 和 Ghostscript 10.08.0。最后一项用合成前体测试真实绘图与核验程序，在独立测试副本运行。

```bash
pixi run --as-is RNAfold --version
pixi run --as-is RNAplot --version
pixi run --as-is gs --version
pixi run --as-is python -B -m unittest -v test_plots
```

06a 在本次输出目录生成绘图工作副本。若版本、模板或 PDF 不符合约定，保留日志，按[核验说明](../06/README.md#结构图与覆盖图核验)排查。不要改写环境中安装的程序。

### 核对软件版本

在 `01-02/` 安装后可先做以下检查。第一条只检查本目录的锁文件。第二条应输出 `5.2`。最后一条检查提交端能否找到 Slurm。

```bash
pixi lock --check --offline
pixi run --as-is -e mirna-qc cutadapt --version
command -v sbatch
```

下表列出影响文件格式、计算或建库的主要版本。完整依赖及构建号见相应锁文件。

| 目录 | 锁定的软件 | 运行时要点 |
|---|---|---|
| 01–02 | Cutadapt 5.2、FastQC 0.12.1、SeqKit 2.10.1、MultiQC 1.33 | 预测工具由项目提供，验证与清洗均用同一版 Cutadapt |
| 03a–03d | Bowtie 1.3.1、gffread 0.12.9、tRNAscan-SE 2.0.13、Infernal 1.1.5、Barrnap 0.9 | 03b 的筛选脚本由本环境 Perl 显式调用。03c 的 C++ 编译器也在本模块内 |
| 04 | ShortStack 4.1.0、miRDeep-P2 1.1.4、sRNAminer 1.1.2 | miRador 用单独源码及 Python 3.7.13。各工具所需的 ViennaRNA 和 SAMtools 版本不同 |
| 05–07 | Python 3.12.16、miRScore 0.3.7、pysam 0.24.0 | 06 使用锁定的 strucVis 1.0.1 和 Ghostscript 10.08.0 绘图及复核。仅调整工作副本的输出段，保留安装目录和评分部分 |
| 08 | R 4.4.3、DESeq2 1.46.0、apeglm 1.28.0 | 必须实际加载包，见下节 |
| 09 | TargetFinder 1.7、sRNAminer 1.1.2 | 另编译的 FASTA 36.3.8g 仅供 sRNAminer 靶标步骤使用，保留 TargetFinder 自己的 FASTA |
| 10 | fastp 1.4.0、Bowtie 1.3.1、ViennaRNA 2.7.2 | `qc` 用 Java 11，PAREsnip2 在默认环境用 Java 8 |
| 11–12 | Python 3.12.16、SciPy 1.17.1 | 富集统计在 11 运行。12 使用本地结果生成 HTML |

## 08 的 R 依赖

在 `08/` 安装后测试实际加载。Pixi 可能跳过安装后脚本，即便锁文件校验和安装成功，R 仍可能缺少数据包。

```bash
pixi run --as-is Rscript --vanilla -e 'library(DESeq2); library(apeglm); library(ggplot2); library(pheatmap); packageVersion("GenomeInfoDbData")'
```

若缺少 `GenomeInfoDbData`，先查看 `.pixi/envs/default/bin/.bioconductor-genomeinfodbdata-post-link.sh`。仅当安装脚本指向 `1.2.13` 时，按下列方式在本模块补装，再运行上面的加载检查。需有对应的 Bioconda 缓存或可访问的数据源。

```bash
pixi run --as-is env PREFIX="$PWD/.pixi/envs/default" installBiocDataPackage.sh genomeinfodbdata-1.2.13
```

补装只针对当前环境，无需为整个用户账号启用所有安装后脚本。恢复后应能加载统计和绘图包并显示 `1.2.13`。这一步只处理指定的数据包。若缺的是其他包、版本不符或无法获取原始数据包，请先保留报错信息，检查锁定环境与软件源。

## 需要另外准备的资源

| 模块 | Pixi 之外的资源 |
|---|---|
| 01–02 | 已随代码附上 DNApi、FindAdapt、公开接头和小型保守序列面板。[来源和许可](../01-02/tools/README.md) |
| 03a–03c | 同一组装的核基因组和 GFF3，miRBase、PmiREN、[Rfam](rfam.md)、4 个 CM 模型。参考库须另行取得 |
| 04 | [miRador 指定提交及本地 miRBase 22.1](../04/README.md)、miRDeep-P2 专用 Rfam 小索引。miRador 使用 Python 3.7 与单独的渠道组合，先确认所在单位允许使用清单中的软件源 |
| 09 | [psRobot v1.2 与 FASTA 36.3.8g](../09/README.md) 原始源码包。在 `mirna-psrobot` 中分别运行 `build_psrobot.sh`、`build_fasta36.sh`。两者都检查源码版本并使用本地独立副本 |
| 10 | [UEA Workbench 4.7_update](../10/README.md) 的 ServerWorkbench.jar、默认规则、数据目录及可执行工具。仅安装 Java 无法执行 PAREsnip2 |
| 11 | 同版基因功能映射。匹配的 mRNA 证据可选，不能用无关材料替代 |

主机需提供 GNU Bash、coreutils、gzip、awk、tar、GNU patch 和集群的 Slurm 命令。可选下载示例使用 GNU Wget。每份作业的 `#SBATCH` 列出资源需求，分区使用集群默认值。如需指定队列，在提交时加 `--partition=分区名`。改变 CPU 或内存时同步核对工具线程和 Java 堆上限。

## 作业资源与故障排查

先为输入规模核算资源。特别留意 03b 的 `rrna.slurm`、04 的大基因组索引和 10c 的 Java 堆。03b 按模型扫描全基因组时，脚本示例的 40 GiB 不一定够用。可在提交单个作业时调整 `--mem`，并根据该任务的峰值内存决定同规模项目的申请量。诊断环境时可在各工作区单独执行 `pixi lock --check --offline` 检查锁文件，不代表所有外部资源已安装。

01a、02b、10a 启动 FastQC 时单独传入 `FONTCONFIG_USE_MMAP=false`。它关闭字体缓存文件的内存映射。该设置只传给 FastQC 子进程，无需修改个人环境或共享字体文件。见 [Fontconfig 官方环境变量说明](https://fontconfig.pages.freedesktop.org/fontconfig/fontconfig-user.html)。若仍出现 JVM 原生错误、进程被信号终止或多份样本同时提示工具故障，先查作业日志和节点。保留数据，避免根据这次运行判定样本质量。

## 单步提交与失败处理

以 [01a](../01-02/01a_raw_qc.slurm) 为例，作业从 `01-02/` 提交，输出日志为 `logs/01a.<作业号>.log`。即使作业成功，也要在 `01a_raw_qc/raw_qc_summary.tsv` 核对文库记录。04 的数组上限读取本次 `inputs/samples.tsv` 的数据行数，10 的逐库参数取自 `libraries.tsv` 的 `library` 列。见 [04 数组命令](../04/README.md#每次单独提交一个步骤)和 [10 单库命令](../10/README.md#独立作业)。

1. 在模块目录执行该步的 `sbatch` 命令。提交成功只代表任务已入队。
2. 查看 `logs/` 和调度器退出状态。集群启用作业记账时，用 `sacct -j JOB_ID -o JobID,State,ExitCode,Elapsed,MaxRSS`，将 `JOB_ID` 换成实际编号。数组任务还要逐项查看退出码。确认该步必要文件齐全，再决定是否提交下一步。脚本不会自动触发下游。
3. 输入或系统故障可能留下部分目录。保留原目录，另建独立运行副本。若引用上游输出，请保持输入版本和路径关系不变。
4. 没有 Slurm 时，可在已分配足够资源的 Linux 机器上用 `bash` 执行普通单步脚本。04 数组任务还依赖 `SLURM_ARRAY_TASK_ID`，09 的部分工具依赖 `SLURM_CPUS_PER_TASK`。请核对文件首部和命令，不能批量把所有 `sbatch` 换成 `bash`。

[各模块输入输出](inputs-outputs.md) · [小型测试](validation.md) · [返回首页](../README.md)
