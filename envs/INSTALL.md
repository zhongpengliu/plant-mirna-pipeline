# 软件准备（setup.sh，一次性）

[通用使用指南](../GUIDE.html)。软件准备只在可联网的登录节点做一次，不运行测序分析；新数据集建立独立工程后直接从模块 01a 开始。

## 谁装什么

- **根目录 `setup.sh`**：下载工作流内固定版本 pixi，装公共 `mirna-core`，再依次运行各模块的 `setup.sh`，最后统一核验并冻结版本（`scripts/verify_envs.sh`）。
- **各模块 `setup.sh`**：从共享 `pixi.toml/pixi.lock` 只装本模块的环境（归属表见 [README.md](README.md)），以及本模块 `lib/` 下的非 conda 软件：
  02 → UMI-tools 核对；04 → miRador、miRDeep-P2 辅助源码与 Rfam/P2 索引；09 → psRobot、TAPIR、MiRNATarget；10 → PAREsnip2。
- **公共函数**：`scripts/env.sh`（pixi 下载、`env_create`、冻结）、`scripts/verify_envs.sh`（核验，不安装，计算节点也可运行）、`scripts/pixi.sh`（手工调用 pixi）。

## 环境后端（v2.2.0）：pixi 全部在工作流目录内

默认 `MIRNA_ENV_BACKEND=pixi`。`setup.sh` 先下载固定版本 pixi 0.84.2（压缩包与程序 sha256 均已钉死）
到 `tools/pixi/bin/pixi`，再按代码根 `pixi.lock` 把环境装到 `.pixi/envs/`（`--frozen`，不重新求解）。
`PIXI_HOME`、包缓存在 `tools/pixi/{home,cache}`，配置是随代码分发的 `tools/pixi/config.toml`
（经 `PIXI_CONFIG_FILE` 使用，不读 `~/.pixi` 或其他用户级配置）；不改 PATH，不写 shell 配置。程序本体约 69 MB、缓存数 GB，不进代码包。

| 场景 | 命令（都在登录节点） |
|---|---|
| 首次安装 | `bash setup.sh` |
| 只装某几个模块 | `bash setup.sh 04 09`（或 `bash modules/04_discovery/setup.sh`） |
| 安装前预检 | `bash setup.sh --check`（写 `state/preflight.tsv`） |
| 目录整体搬到新路径或复制后 | `bash setup.sh --rebuild`（默认离线，用目录内缓存；`--online` 允许补下载） |
| 只核验（计算节点也可） | `bash scripts/verify_envs.sh [环境名]` |
| 手工调用 pixi | `bash scripts/pixi.sh <参数>`（如 `list -e mirna-qc`） |
| 无网络的机器先拿 pixi | 在别处下载 `pixi-x86_64-unknown-linux-musl.tar.gz` 后 `MIRNA_PIXI_ARCHIVE=<文件> bash setup.sh` |

计算节点：分析步骤经 `mirna_env` 以 `pixi run --frozen --no-install` 运行，环境缺失或目录搬动过时立即报错并提示上述登录节点命令，绝不下载或安装。
`MIRNA_ENV_BACKEND=micromamba` 时照旧使用服务器已有的 micromamba `mirna-*` 环境（回退）。
创建与冻结的后端差异只在 `scripts/env.sh`；pixi 冻结记录：`state/pixi.toml`、`state/pixi.lock`、`state/<env>.packages.txt` 与版本表。

## 新服务器首次准备

进入代码工程根目录，运行：

```bash
bash setup.sh
```

入口按上面“谁装什么”的顺序自动完成全部步骤，不要再逐个重复执行。

完整安装包括 MiRNATarget 独立环境 `mirna-mirnatarget`，并新增降解组专用 `mirna-degradome`，不将历史环境总数当通用要求。只需补装第五路或更新其运行补丁时，执行 `bash $PROJECT_ROOT/modules/09_target_prediction/lib/install/install_target_tools.sh mirnatarget`；它只处理此环境，不重装其余工具。配对列修复保留原始 SSEARCH 行末空格，scorer 和包装程序拒绝异宽记录；原始源码保存在 `original/`、补丁应用于 `runtime/`，manifest 记录 `patch_sha256` 与 `scoring_revision=alignment-columns-v1`。安装后仍需由 09/02 入口单独重跑第五路，旧结果不会自动修复。MiRNATarget 是第三方 psRNATarget-style 实现，不是官方 psRNATarget 本地版或等价实现，详见[模块 09 分支说明](../modules/09_target_prediction/02_predict/mirnatarget/README.html)。

## 已有 `mirna-*` 环境的一次性补齐

仍使用同一正式入口：

```bash
bash setup.sh --existing
```

此模式跳过 Conda 环境创建，不创建或重建任何 Conda 环境；它会补齐/升级公共源码、靶标工具、P2 公共参考索引和入口，再完成版本核验。该完整链路成功结束前，不能把环境视为已准备好。不要通过逐个手动运行 repair 脚本来完成正式安装。

## 已有质控环境只补装 fastp（仅 micromamba 回退后端；pixi 锁已含 fastp 1.4.0）

新降解组预处理复用 `mirna-qc`，新增依赖固定为 `fastp=1.4.0`（[官方发行版](https://github.com/OpenGene/fastp/releases/tag/v1.4.0)、[Bioconda 配方](https://github.com/bioconda/bioconda-recipes/blob/master/recipes/fastp/meta.yaml)）。在工程根目录只执行以下增量安装与单环境核验，无需运行上述完整安装入口：

```bash
micromamba install -n mirna-qc --freeze-installed \
  --override-channels -c conda-forge -c bioconda fastp=1.4.0
bash scripts/verify_envs.sh mirna-qc
```

`--freeze-installed` 保留已有依赖版本；若无法在此约束下安装，应保留报错，不移除此选项升级旧依赖。核验检查 `fastp --version`，并将该环境的软件版本记录到 `state/mirna-qc.versions.tsv`，同时更新其独立锁文件及共享登记。

## 已有服务器只增加 PAREsnip2

已有其他正常环境时，只执行这条正常安装入口，不重建其余 14 个环境：

```bash
bash $PROJECT_ROOT/modules/10_degradome/lib/install_paresnip2.sh
```

该入口读取 [envs/10_degradome.yml](10_degradome.yml)，创建或复用 `mirna-degradome`，准备固定官方 UEA Workbench `4.7_update` 分发包（[官方目录](https://sourceforge.net/projects/srnaworkbench/files/Version4/)标注 2020-03-17），在共享 `sources/UEA_Workbench` 保存程序，并记录下载校验、实际 Java／RNAplex 等版本及入口。一次性小输入烟雾测试用于发现安装问题；其中的 50 nt 是测试样例，不限制正式输入，也不代表真实数据已全量运行。

安装中断时保留已有环境、下载包和解压目录，更新代码后重新执行同一入口即可。入口校验并复用完整缓存，不要求删除重装；失败不登记成功，真实能力检查可能重新运行。成功记录中的规则指纹与能力检查字段统一合并，避免重复关键字导致记录写入失败。

正式评分显式使用同一官方分发包中的 `data/default_params/paresnip2_allen.cfg`，保留规则来源和校验记录。模块 10/03 核验安装完整性后，直接按每库实际最短／最长降解 read 设置参数，原样提交序列；不设人为 50 nt 限制，不在每个工程重复做额外长度测试。原始安装测试记录保留；正常分析不截短、不重新安装，仍核对运行状态、日志、CSV 和切割点原始峰。

模块 10 分工如下；实际精确版本以成功安装及本轮日志为准：

| 环境／资源 | 来源 | 使用位置 |
|---|---|---|
| `mirna-qc` | 原质控环境，含 FastQC 与 fastp 1.4.0 | 10/01 原始和清洁质控、去接头 |
| `mirna-core` | 原通用 Python 环境 | 10/02 输入准备、10/05 联合关联 |
| `mirna-degradome` | `envs/10_degradome.yml` | 10/03 PAREsnip2、精确峰比对；10/04 Python／Matplotlib 绘图 |
| 共享 `sources/UEA_Workbench` | 固定官方分发包，不由旧工程复制 | 提供 Java 程序、官方 Allen 规则及所需组件 |

安装不运行测序分析。安装成功、样本配置和上游结果齐备后，模块 10 只运行 `bash $PROJECT_ROOT/modules/10_degradome/run.slurm`；五步内部脚本由其自动调用。完整解释见 [模块 10 手册](../modules/10_degradome/README.html)。

## 新数据集不运行 setup.sh

每份新数据复制一份干净工程，设置该工程的 `config/project.env`、`config/samples.tsv`、`config/comparisons.tsv`，然后从模块 01a 运行。软件环境和公共资源按同一 Linux 用户共享，输入、状态、日志和分析结果按工程隔离。

共享软件和参考资源默认放在 `${HOME}/.local/share/plant-mirna`。若首次准备时设置了自定义 `MIRNA_SHARED_ROOT`，后续工程应使用同一路径。工程根目录由 `scripts/project.sh` 自动发现，无需硬编码路径。

## 旧工程来源迁移

只有公共源码仍位于特殊旧工程布局、需要从该来源迁移时，才将 `scripts/register_existing.sh` 作为高级可选工具使用。常规新服务器安装和已有环境补齐都使用 `bash setup.sh`，不要求单独登记或手动 repair。

配置说明见 [config/README.md](../config/README.md)。软件定义位于 `envs/`，当前工程的版本与日志记录在 `state/` 和 `logs/setup/`。
