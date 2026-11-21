# Conda 环境定义

## v2.2.0：pixi 为默认环境后端（micromamba 保留为回退）

- 本目录 YAML 仍是**唯一**依赖来源。`pixi.toml`（代码根）由 `python3 scripts/pixi_manifest.py` 生成：每个 YAML → 同名 pixi feature + environment（如 `01_qc.yml` → 环境 `mirna-qc`），频道 conda-forge + bioconda，平台 linux-64；`=X` 转为 `X.*`。
- 列出 `defaults` 的 YAML（`04_mirador.yml`：python 3.7.13 只在 Anaconda main 有）在 pixi 中追加 `https://repo.anaconda.com/pkgs/main` 并设 `channel-priority = "disabled"`，对应 micromamba 创建时的 `CONDA_CHANNEL_PRIORITY=flexible`。
- `pixi.lock` 固定全部 15 个环境的每个包（含构建号与 URL/sha256）；由 setup.sh 在登录节点用工作流内 pixi 安装（`--frozen`，不重新求解），见 `envs/INSTALL.md`。
- 改依赖：改 YAML → `python3 scripts/pixi_manifest.py` → `bash scripts/pixi.sh lock` → 提交 `pixi.toml` 与 `pixi.lock`（测试会检查 `pixi.toml` 与 YAML 一致）。
- micromamba 回退：`MIRNA_ENV_BACKEND=micromamba` 时按 YAML 创建 / 复用已有 `mirna-*` 环境，行为与 v2.1.12 相同。
- `04_mirdp2.yml` 的 `blast=2.13.0` 与 `samtools=1.21` 在当前频道已无共同解（两种后端均失败），v2.2.0 放宽为 `blast>=2.13.0`（miRDP2 流程不调用 blast），详见 YAML 注释与审计报告。
- `08_targets.yml` 原来不写 blast 版本，pixi 解到 blast 2.5.0，其二进制链接宿主机 `libnsl.so.1`，admin1 上 `blastn` 无法启动（本机因系统自带该库而未暴露）。v2.2.0 钉为 `blast=2.17.0`（与 mirdp2 相同）。`scripts/verify_envs.sh` 对所有含 BLAST 的环境实际运行 `blastn -version`，并用 `ldd` 拒绝依赖 `libnsl.so.1` 的二进制。

自 2026-10-19 起，所有环境统一使用 `mirna-*`，不绑定沿阶草或其他物种。当前脚本只调用新名称；已有 `op-mirna-*` 不会被当作同名新环境，也不会被自动改名。不要直接移动 Conda 环境文件夹，应按新的 YAML 创建并重新记录版本。

每个关键模块使用独立环境，以隔离相互冲突的 Python、Perl、R、samtools 和 ViennaRNA 依赖。

- `00_core.yml` → `mirna-core`：通用格式、FASTA/GFF/BAM 工具。
- `01_qc.yml` → `mirna-qc`：FastQC、MultiQC、Cutadapt、Trim Galore 2.3.0、SeqKit、UMI-tools 和 miRTrace 1.0.1（01c；与 FastQC 共用 openjdk）。
- `04_shortstack.yml` → `mirna-shortstack`：ShortStack 独立预测。
- `04_mirador.yml` → `mirna-mirador`：miRador 的旧版依赖栈。
- `04_mirdp2.yml` → `mirna-mirdp2`：miRDeep-P2 1.1.4。
- `04_srnaminer.yml` → `mirna-srnaminer`：sRNAminer 1.1.2 和全部官方依赖。
- `06_mirscore.yml` → `mirna-mirscore`：miRScore 0.3.7、strucVis 和 Ghostscript/PDF 工具。
- `07_quantification.yml` → `mirna-quantification`：miRDeep2 2.0.1.3（作者 v0.1.3）的 quantifier.pl、Bowtie；只定量，不重跑预测。
- `07_rstats.yml` → `mirna-rstats`：DESeq2、绘图和富集。
- `08_targets.yml` → `mirna-targets`：靶标预测通用工具。
- `08_targetfinder.yml` → `mirna-targetfinder`：TargetFinder 1.7、Perl、FASTA3。
- `08_psrobot.yml` → `mirna-psrobot`：官方 psRobot_tar 1.2 的 GCC/OpenMP 编译与运行依赖。
- `08_tapir.yml` → `mirna-tapir`：官方 TAPIR-hybrid 的 Perl/GCC 依赖；trh 从固定源码编译，不以普通 RNAhybrid 替代。
- `08_mirnatarget.yml` → `mirna-mirnatarget`：Python 3.11 和 FASTA36；MiRNATarget 是两款 Python 标准库脚本，不需要 Java。
- `10_degradome.yml` → `mirna-degradome`：降解组独立环境，供固定官方 Workbench 的 PAREsnip2 及真实峰图整理使用；由模块 10 的 setup.sh（`lib/install_paresnip2.sh`）准备，Java、RNAplex、Python／Matplotlib 的实际版本及官方包指纹以安装记录为准。预处理仍使用已有 `mirna-qc` 的 FastQC 和 fastp 1.4.0，输入与关联使用 `mirna-core`。

YAML 是“直接依赖清单”，不是最终锁文件。成功安装后，`scripts/verify_envs.sh` 会把完整包集合写入 `state/`，并同步到公共目录的 `metadata/environments/`；后续复现优先使用 `.explicit.txt` 锁文件。已有正常的 `mirna-*` 环境无需重建，也不需要每个新工程重新安装。

不要手动把 miRador 安装进 ShortStack 环境。

已有服务器只新增 sRNAminer：运行 `bash setup.sh 04`。
已有服务器只新增定量环境：运行 `bash setup.sh 07`。
已有服务器只新增四个独立靶标环境：运行 `bash modules/09_target_prediction/lib/install/install_target_tools.sh`；已有 sRNAminer 环境不修改，与这四路合计五路预测。
只新增第五路 MiRNATarget：运行 `bash modules/09_target_prediction/lib/install/install_target_tools.sh mirnatarget`。该入口只创建或复用 `mirna-mirnatarget`，不重建、不补装其他环境；安装后只检查帮助和来源哈希，不运行模块 09。
以后新服务器：`setup.sh` 读取当前全部环境定义，再准备固定源码入口；TAPIR 正常安装自动应用记录的补丁并编译，不需要独立修复。环境同名则复用；手工编译的 TAPIR 仅在当前二进制及补丁哈希一致时保留，不一致时重新编译。环境数量以当前 YAML 定义为准，不把历史数量当通用要求。

已有服务器首次增加降解分析，只需运行 `bash $PROJECT_ROOT/modules/10_degradome/lib/install_paresnip2.sh`；独立准备 `mirna-degradome` 与共享 `sources/UEA_Workbench`，不重建其他环境。正常分析运行 `modules/10_degradome/run.slurm`，不会安装环境；新工程继续复用公共软件。代码接入及安装记录不等于本批真实数据已完成 Linux 全量分析。

MiRNATarget 固定作者提交 `ea5d66e5c547bda2d171af0a9451b7d72a78ac44`（2023-02-13）；安装时下载并核对压缩包 SHA256，不从旧工程复制源码。上游压缩包没有许可证文件，因此分发包不内置其源码。共享目录 `sources/MiRNATarget/original/` 保存原始脚本，`runtime/` 保存自动应用补丁后的脚本；专用环境提供 `mirnatarget-parse-ssearch` 和 `mirnatarget-score`，入口固定调用该环境 Python。来源、补丁及文件哈希保存在共享 `metadata/MiRNATarget.*`，只有逐项一致才复用安装。

记录的补丁只允许 SSEARCH 第 100 条及以后查询标题不带前导空白，以及将隐藏的长度限制改为显式 `--minimum_alignment_length`（默认 20）和已有 `--maximum_alignment_length`（默认 22）。罚分规则、E=5、计分长度 19、种子区 2–13 保留；处理新长度时由预测入口显式传入长度范围。

已有环境统一使用 `bash setup.sh --existing`，不创建或重建环境。Rfam 15.1 公共索引和 P2 入口也由该正式入口自动准备，最后统一核验；不再把单独运行 repair 脚本列为常规步骤。每份新数据集直接配置工程并从模块 01 开始。

## 环境归属（v2.2.0）

全工程只有一份 `pixi.toml/pixi.lock`；每个模块的 `setup.sh` 用 `install_envs` 列出本模块用到的环境，只装这些（`tests/test_layout.py` 检查每个环境都有模块负责、代码里用到的环境都由所在模块安装）。一个模块一个环境做不到：同一模块内的工具钉死了互不兼容的版本：04 的 miRador 要 python 3.7.13（仅 Anaconda main 频道），sRNAminer 要 3.10，mirna-core 是 3.12；09 的 MiRNATarget 要 3.11，sRNAminer 3.10，其余 3.12；合并只能改版本，结果就不再与已验证的版本一致。`mirna-core` 又被所有模块共用。因此保留按软件划分的 15 个环境，由模块认领：

| 模块 | setup.sh 安装的环境 |
|---|---|
| 根目录 setup.sh（公共，先装） | mirna-core |
| 01a_raw_qc | mirna-core、mirna-qc |
| 01b_library_structure | mirna-core |
| 01c_mirtrace | mirna-core、mirna-qc |
| 02_trim_clean | mirna-core、mirna-qc |
| 03_reference | mirna-core、mirna-mirdp2 |
| 03b_contamination | mirna-core |
| 04_discovery | mirna-core、mirna-shortstack、mirna-mirador、mirna-mirdp2、mirna-srnaminer |
| 05_consensus | mirna-core |
| 06_validation | mirna-core、mirna-mirscore |
| 06b_annotate_homology | mirna-core |
| 07_quantification | mirna-core、mirna-quantification |
| 08_differential_expression | mirna-core、mirna-rstats |
| 09_target_prediction | mirna-core、mirna-targets、mirna-targetfinder、mirna-psrobot、mirna-srnaminer、mirna-tapir、mirna-mirnatarget |
| 10_degradome | mirna-core、mirna-qc、mirna-degradome |
| 11_enrichment_validation | mirna-core、mirna-rstats |
| 12_report | mirna-core、mirna-rstats |
