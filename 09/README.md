# 09　植物 miRNA 靶标预测

[作业与资源](../docs/jobs.md#09-候选靶标与逐比较关联) · [输入输出清单](../docs/inputs-outputs.md) · [Pixi 配置](pixi.toml) · [版本锁定](pixi.lock)

| 开始和交付 | 在 `09/` 目录操作 |
|---|---|
| 初次安装 | `pixi install --locked --all` |
| 输入 | 使用 03a 主参考的完整转录本、07a 的双臂序列和 08a 的资格表。09d 再连接 08c 及已完成的稳定性检查。 |
| 验收 | 三项 09b 都要成功。核对 09c 的精确切点和共享关系，09d 的查询表应保留零靶标序列。没有配套降解组时可在此交付。 |

目标是识别有序列依据的候选配对，保留可能解释同一切割信号的所有成熟序列。此模块不使用降解组数据筛选候选，不重新拟合表达模型。每一步都在 09 目录中单独运行，输出目录存在即停止。

## 安装一次

Linux x86-64、Slurm、Pixi、GNU patch、tar 和 sha256sum。按集群选择分区并核对 CPU、内存和时限。使用新目录，保留空的 `logs/`。运行 `pixi install --locked --all`。默认环境用于整理，三款软件各用独立环境。

若按下面的相对路径放置源码归档，先在 `09/` 中执行 `mkdir tools`。已有该目录时先核实文件，避免覆盖。两份压缩包均保留原始内容。

另备作者的 [psRobot v1.2 源码包](https://omicslab.genetics.ac.cn/psRobot/program/WebServer/psRobot_v1.2.tar.gz)。在 09 内单独运行 `pixi run --as-is -e mirna-psrobot bash build_psrobot.sh tools/psRobot_v1.2.tar.gz`，替换实际路径。保留旧版指定的源码校验与内存边界补丁，防止把补丁用于其他版本。只构建靶标程序，无需全局安装。执行 `pixi run --as-is python -B -m unittest -v` 检查示例。

还需 [FASTA 36.3.8g 原始源码包](https://github.com/wrpearson/fasta36/archive/refs/tags/fasta-v36.3.8g.tar.gz)。放在本地 `tools/` 下，单独在 09 执行一次。

```bash
pixi run --as-is -e mirna-psrobot bash build_fasta36.sh tools/fasta-v36.3.8g.tar.gz
```

构建沿用锁定的编译环境和 Bioconda 同源归档。脚本校验归档、应用 `fasta36_seed.patch` 并生成 `fasta36/bin/fasta36`，结尾检查版本。输出目录已存在时停止。此程序仅供 09b 的 sRNAminer 调用，不替换已安装的工具。若构建或运行失败，保留日志，不能以未固定的 PATH 版本代替。

FASTA36 的[统计采样](https://github.com/wrpearson/fasta36/blob/fasta-v36.3.8g/src/comp_lib9.c)调用[随机初始化](https://github.com/wrpearson/fasta36/blob/fasta-v36.3.8g/src/mrandom.c)。补丁为主程序传入 1，工作线程传入 2 加内部 worker 编号。Java 保留原设置 `--maxThreadNum 16`，它还控制查询序列怎样分批。`shims/fasta36` 只将每次引擎调用的 `-T 16` 改为 `-T 1`，避免工作线程返回顺序影响采样。传参格式不符即停止。直接把 Java 参数设成 1 会改变分批，可能使临界命中进出结果。保留统计估计方法、配对规则、阈值和十列原始结果。此步骤会比多线程耗时更长，大转录组需预留时间。重复运行须同时比较识别键、配对分、E 值及比特分数。

**安装验收**　检查 `psrobot/psRobot_tar` 和 `fasta36/bin/fasta36` 都可执行，后者编译日志末尾应有 `36.3.8g`。两个构建步骤各自在新目录生成程序。已有构建目录时先核实来源，不能用其他路径下的同名工具代替。

## 分步运行

| 单独提交 | 输入和用途 | 结束后核对 |
|---|---|---|
| `sbatch 09a.slurm` | 03a 主参考、07a 非冗余序列和 08a 检验范围 | `09a/summary.tsv`、`mirnas.tsv`、`mature.fa`、`transcripts.tsv`、`transcripts.fa` |
| `sbatch 09b_targetfinder.slurm` | TargetFinder 1.7，罚分上限 4，table，正向转录本 | `09b_targetfinder/targets.raw.tsv` |
| `sbatch 09b_psrobot.slurm` | psRobot v1.2，-ts 2.5，其他配对规则沿用原版 | `09b_psrobot/targets.raw.gTP` |
| `sbatch 09b_srnaminer.slurm` | sRNAminer 1.1.2 官方 Java 靶标引擎，score 5，maxMisM 6，evalue 10000，不分片、不查反链 | `09b_srnaminer/targets.raw.tsv` |
| `sbatch 09c.slurm` | 待三项 09b 全部成功，统一方向，查回输入，整合位点及基因 | `09c/guides.tsv`、`unresolved.tsv`、`sites.tsv`、`shared.tsv`、`pairs.tsv` |
| `sbatch 09d.slurm` | 09c 和 08c 完成后关联表达与配对。若评估 P1，需先完成 08d 和 08g | `09d/guides_by_contrast.tsv`、`pairs_by_contrast.tsv`、`summary.tsv`、`priority.tsv`，到此停止 |

三项 09b 可分别提交。各自读相同的短编号 FASTA，保留对应关系。sRNAminer 会写索引，使用私有副本。TargetFinder 和 Java 入口可能忽略底层程序失败，故保留 `shims/`、子任务检查和错误日志。psRobot 也会检查输出及日志。程序完成且检查通过后才会出现正式原始文件。零命中和作业失败分开处理。

**顺序与交接**　先核对 09a 两份 FASTA 和各自的编号表。三款 09b 程序可独立提交，全部读取同一批查询。保留 09a 文件的原始顺序及分批，改变查询集合或排列可能改变临界命中。[10b_index](../10/README.md) 使用此处的转录本。10c 使用完整查询，10d 还需要 09c 的切点。11 按 09d 的全查询表核对每个比较，零靶标查询也保留。详见[交接说明](handoff.md)。

## 输入约定

- 从 `../03a/main_reference.tsv` 取 `genes` 和 `fasta_index` 对应的相对路径，使用 `genes.gff3` 同目录的 `transcripts.fa`。由 03a 确认组装与外显子拼接。保留所有注释异构体，按转录方向书写。只有 CDS 的模型在 scope 中标明，无法据此判断 UTR。若移动过主参考，需保持两文件配套。
- 09a 核对 `genes` 版本与 `02_compare/<版本>/genes.gff3`、`fasta_index` 与 `01_genome/genome.fa.fai`。若登记 `genome`，其版本必须与索引一致，注释可独立命名。若有 `02_compare/versions.tsv`，再核对基因、转录本和外显子段数。ID 和长度一致仍可能存在等长序列替换，须保留 03a 核验过的整套输入。
- `../07/07a/mirna_sequences.tsv` 中 DETECTED 且为 S1 或 S2 的完整序列均进入预测。与 `../08/08a/eligibility.tsv` 检查一致性。LOW 和 Cook 未通过不影响预测。各前体、家族、臂或个别样本不另设查询。S1 是主集，S2 仅补充。
- `09a/mirnas.tsv` 中的 `classified_te` 沿用 08a 的 TRUE、FALSE 或 NA。旧版 08a 在跳过 07d 时没有该列，按 NA 传递，不改变查询集合。其余缺失或冲突的必需字段仍会报错。
- 继承本流程针对旧 C 程序的保护范围。成熟序列仅接受可定位 10/11 位的 11–30 nt 无歧义序列，转录本小于 100 万 nt，总数不超过 100 万条。超限停止，不能截短。目标序列可含 IUPAC 碱基，命中覆盖歧义碱基则单列。常规应用仍应遵循上游的植物小 RNA 长度窗口。

**09d 的交接检查**　以 `../08/08a/contrasts.tsv` 为比较清单，逐项核对 08c 的方向、TEST 序列和本层 BH 分母。08d、08g 可分别省略，若有对应输出目录则必须有完整表，且与主分析值和稳定性标记一致。09c 的逐查询、逐层配对总数须与唯一的序列和基因组合相符，允许零命中。缺整组比较、异常对照、重复或缺失配对都会停止。稳定性仅涵盖已评估的参照和留出方案，无法排除共同偏差。

## 整合规则

1. `predictions.tsv` 保存每一条原始命中的软件、行号、分数、原坐标、标准坐标和比对串。按 miRNA 3′→5′、转录本 5′→3′ 展示。sRNAminer 的显示列数包括缺口，以靶序列实际碱基数恢复终点。核对输入、位置和方向。不一致者进入 `unresolved.tsv`，不计票。不同软件原分数不能相加或直接排序。
2. 转录本为 1-based 闭区间。从成熟体真实 5′ 端计第 10、11 位，跳过两侧各自的缺口。第 11 位对面的碱基必须是第 10 位对面碱基的直接前一位，中心两对均为 Watson–Crick 时才给出 `anchor`，即第 10 位对面的碱基，代表预测的 3′ 片段 5′ 起点。切割键为 `anchor−1 | anchor`。该定位定义参照 [PAREsnip2 论文](https://academic.oup.com/nar/article/46/17/8730/5051834)。双标准配对是本流程的保守分层选择，非经典配对仍可能有功能。[植物非经典配对实例](https://doi.org/10.1093/nar/gku157)
3. 仅当完整成熟序列、同一转录本和精确 anchor 三者一致时才合票，每工具最多一票。T1 为两款或三款，T2 为一款。相差 1 nt 只标记，不合并。T3 收录已能回查序列但中心出现 G:U、错配、缺口或覆盖不足的区间，按相同序列、转录本及起止坐标汇总。T3 的 `projected_10` 仅描述几何投影，不能作为正式切割坐标。
4. 先定每条序列与每个基因的最强单个位点等级，再按同级票数留出所有并列首位。异构体不能拼票。跨转录本只按染色体、链、切割键两侧基因组坐标识别重复和竞争，保留跨外显子连接。不同成熟序列共享同一键时，在 `shared.tsv` 中列出所有候选，包括 LOW。当前未覆盖未检出序列、S3 和其他未查询的小 RNA。工具间存在相关性，票数不是概率，预测也不等同于实际切割。
5. `09d/guides_by_contrast.tsv` 保留每条序列的每个比较，含无靶标、LOW、UNTESTED。所有关系见 `pairs_by_contrast.tsv`。仅将 08c 的 UP/DOWN 纳入 `priority.tsv`。S1/T1 为正式差异关联，S1/T2 单工具补充，S2/T1–T2 单列，T3 仅探索。重复出现的表达统计量属于同一次序列检验。可选 `../08/08d/all.tsv` 的 clean_depth 对照及 `../08/normalization/stability.tsv` 的逐比较稳定性仅在 09d 标注，11c 用它们判断 P1。SENSITIVE 表示换用 Clean 总量后未保留主判定，CLEAN_ONLY 表示仅在该替代情景达到优先标准。未评估留空。
6. `09d/summary.tsv` 按比较、序列层级和预测层级统计。不同层级的基因或序列可能重复，不能直接相加。后续模块约定见[衔接说明](handoff.md)。

[返回总览](../README.md) · [输入与输出](../docs/inputs-outputs.md) · [Pixi 环境](../docs/pixi.md)
