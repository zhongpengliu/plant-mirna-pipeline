# 在 Linux 上使用 Pixi

01a、02b、10a 启动 FastQC 时单独传入 `FONTCONFIG_USE_MMAP=false`。它关闭字体缓存文件的内存映射。该设置只传给 FastQC 子进程，无需修改个人环境或共享字体文件。见 [Fontconfig 官方环境变量说明](https://fontconfig.pages.freedesktop.org/fontconfig/fontconfig-user.html)。若仍出现 JVM 原生错误、进程被信号终止或多份样本同时提示工具故障，先查作业日志和节点。保留数据，避免根据这次运行判定样本质量。

先为输入规模核算资源。特别留意 03b 的 `rrna.slurm`、04 的大基因组索引和 10c 的 Java 堆。03b 按模型扫描全基因组时，脚本示例的 40 GiB 不一定够用。可在提交单个作业时调整 `--mem`，并根据该任务的峰值内存决定同规模项目的申请量。诊断环境时可在各工作区单独执行 `pixi lock --check --offline` 检查锁文件，不代表所有外部资源已安装。

每个模块目录是独立的 Pixi 工作区。01 与 02 共用 `01-02/`，03a 至 03d 各自独立。请保留相邻目录、脚本、锁文件和 `logs/`。本版本只有 `linux-64` 锁文件，测试环境为 Linux x86-64、Pixi 0.82.0。其他平台需另行验证。

## 安装和检查

按 [Pixi 安装说明](https://pixi.prefix.dev/latest/installation/) 安装。提交 Slurm 前用 `command -v pixi` 和 `pixi --version` 确认当前终端和计算节点都能找到同一份可执行文件。如果 Pixi 安装在用户默认目录，可在提交前运行 `export PATH="$HOME/.pixi/bin:$PATH"`。请使用能让登录节点和计算节点共同访问的工作目录。

在**本次要运行的模块目录**中选择一条安装命令。不要在根目录求解一个跨模块环境。

| 所在目录 | 首次安装 | 执行环境 |
|---|---|---|
| `01-02/` | `pixi install --locked -e mirna-qc` | `mirna-qc`，含 FastQC、MultiQC、SeqKit、Cutadapt |
| `03a/`、`03b/`、`03c/`、`03d/` | 在每个所需目录内各执行 `pixi install --locked` | 默认环境。依次提供基因组工具、ncRNA 搜索、Bowtie 及 C++、可选来源诊断 |
| `04/` | `pixi install --locked --all` | `mirna-core`、`mirna-shortstack`、`mirna-mirador`、`mirna-mirdp2`、`mirna-srnaminer` |
| `05/`、`06/`、`07/` | 在各目录内分别执行 `pixi install --locked` | 05、07 用 Python 标准库。06 包含 miRScore、Bowtie、ViennaRNA、SAMtools、pysam |
| `08/` | `pixi install --locked` | R、DESeq2、apeglm、ggplot2、pheatmap。运行下方加载检查 |
| `09/` | `pixi install --locked --all` | 默认 Python，另有 `mirna-targetfinder`、`mirna-psrobot`、`mirna-srnaminer` |
| `10/` | `pixi install --locked --all` | 默认 Python、Java 8、Bowtie、ViennaRNA。`qc` 提供 fastp、FastQC、MultiQC |
| `11/`、`12/` | 在各目录内分别执行 `pixi install --locked` | 11 用 Python 和 SciPy，12 用 Python 标准库 |

[`install --locked`](https://pixi.prefix.dev/latest/reference/cli/pixi/install/) 检查清单与锁文件是否匹配。缓存完整时可加 `--offline`，缺包时需先配置可用的下载源。脚本使用 [`run --as-is`](https://pixi.prefix.dev/latest/reference/cli/pixi/run/) 运行已安装环境，避免计算节点重新求解。不要在已完成的项目里更新锁文件。04 的部分程序从模块下 `.pixi/envs/` 定位安装文件，请使用默认环境目录布局。

## 08 的 R 依赖

在 `08/` 中测试实际加载，不能仅看安装退出码。

```bash
pixi run --as-is Rscript --vanilla -e 'library(DESeq2); library(apeglm); packageVersion("GenomeInfoDbData")'
```

若缺少 `GenomeInfoDbData`，先查看 `.pixi/envs/default/bin/.bioconductor-genomeinfodbdata-post-link.sh`。仅当安装脚本指向 `1.2.13` 时，按下列方式在本模块补装，再运行上面的加载检查。需有对应的 Bioconda 缓存或可访问的数据源。

```bash
pixi run --as-is env PREFIX="$PWD/.pixi/envs/default" installBiocDataPackage.sh genomeinfodbdata-1.2.13
```

## 需要另外准备的资源

| 模块 | Pixi 之外的资源 |
|---|---|
| 01–02 | 已随代码附上 DNApi、FindAdapt、公开接头和小型保守序列面板。[来源和许可](../01-02/tools/README.md) |
| 03a–03c | 同一组装的核基因组和 GFF3，miRBase、PmiREN、[Rfam](rfam.md)、4 个 CM 模型。参考库须另行取得 |
| 04 | [miRador 指定提交及本地 miRBase 22.1](../04/README.md)、miRDeep-P2 专用 Rfam 小索引。miRador 使用 Python 3.7 与单独的渠道组合，先确认所在单位允许使用清单中的软件源 |
| 09 | [psRobot v1.2](../09/README.md) 原始源码包。单独执行 `build_psrobot.sh`，使用专用编译环境。源码版本校验和兼容补丁用于防止错配 |
| 10 | [UEA Workbench 4.7_update](../10/README.md) 的 ServerWorkbench.jar、默认规则、数据目录及可执行工具。仅安装 Java 无法执行 PAREsnip2 |
| 11 | 同版基因功能映射。匹配的 mRNA 证据可选，不能用无关材料替代 |

主机需提供 GNU Bash、coreutils、gzip、awk、tar、GNU patch 和集群的 Slurm 命令。可选下载示例使用 GNU Wget。每份作业的 `#SBATCH` 列出资源需求，分区使用集群默认值。如需指定队列，在提交时加 `--partition=分区名`。改变 CPU 或内存时同步核对工具线程和 Java 堆上限。

## 单步提交与失败处理

1. 在模块目录执行该步的 `sbatch` 命令。提交成功只代表任务已入队。
2. 查看 `logs/` 和调度器退出状态。确认该步必要文件齐全，再决定是否提交下一步。脚本不会自动触发下游。
3. 输入或系统故障可能留下部分目录。保留原目录，另建独立运行副本。若引用上游输出，请保持输入版本和路径关系不变。
4. 没有 Slurm 时，可在已分配足够资源的 Linux 机器上用 `bash` 执行普通单步脚本。04 数组任务还依赖 `SLURM_ARRAY_TASK_ID`，09 的部分工具依赖 `SLURM_CPUS_PER_TASK`。请核对文件首部和命令，不能批量把所有 `sbatch` 换成 `bash`。

[各模块输入输出](inputs-outputs.md) · [小型测试](validation.md) · [返回首页](../README.md)
