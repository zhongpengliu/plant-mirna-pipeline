# 09　植物 miRNA 靶标预测

目标是识别有序列依据的候选配对，保留可能解释同一切割信号的所有成熟序列。此模块不使用降解组数据筛选候选，不重新拟合表达模型。每一步都在 09 目录中单独运行，输出目录存在即停止。

## 安装一次

Linux x86-64、Slurm、Pixi、GNU patch、tar 和 sha256sum。按集群选择分区并核对 CPU、内存和时限。使用新目录，保留空的 `logs/`。运行 `pixi install --locked --all`。默认环境用于整理，三款软件各用独立环境。

另备作者的 [psRobot v1.2 源码包](https://omicslab.genetics.ac.cn/psRobot/program/WebServer/psRobot_v1.2.tar.gz)。在 09 内单独运行 `pixi run --as-is -e mirna-psrobot bash build_psrobot.sh tools/psRobot_v1.2.tar.gz`，替换实际路径。保留旧版指定的源码校验与内存边界补丁，防止把补丁用于其他版本。只构建靶标程序，无需全局安装。执行 `pixi run --as-is python -B -m unittest -v` 检查示例。

## 分步运行

| 单独提交 | 输入和用途 | 结束后核对 |
|---|---|---|
| `sbatch 09a.slurm` | 03a 主参考、07a 非冗余序列和 08a 检验范围 | `09a/summary.tsv`、`mirnas.tsv`、`transcripts.tsv` |
| `sbatch 09b_targetfinder.slurm` | TargetFinder 1.7，罚分上限 4，table，正向转录本 | `09b_targetfinder/targets.raw.tsv` |
| `sbatch 09b_psrobot.slurm` | psRobot v1.2，-ts 2.5，其他配对规则沿用原版 | `09b_psrobot/targets.raw.gTP` |
| `sbatch 09b_srnaminer.slurm` | sRNAminer 1.1.2 官方 Java 靶标引擎，score 5，maxMisM 6，evalue 10000，不分片、不查反链 | `09b_srnaminer/targets.raw.tsv` |
| `sbatch 09c.slurm` | 待三项 09b 全部成功，统一方向，查回输入，整合位点及基因 | `09c/guides.tsv`、`unresolved.tsv`、`sites.tsv`、`shared.tsv`、`pairs.tsv` |
| `sbatch 09d.slurm` | 09c 和 08c 完成后关联表达与配对。若评估 P1，需先完成 08d 和 08g | `09d/summary.tsv`、`priority.tsv`，到此停止 |

三项 09b 可分别提交。各自读相同的短编号 FASTA，保留对应关系。sRNAminer 会写索引，使用私有副本。TargetFinder 和 Java 入口可能忽略底层程序失败，故保留 `shims/`、子任务检查和错误日志。psRobot 也会检查输出及日志。程序完成且检查通过后才会出现正式原始文件。零命中和作业失败分开处理。

## 输入约定

- 从 `../03a/main_reference.tsv` 取 `genes` 和 `fasta_index` 对应的相对路径，使用 `genes.gff3` 同目录的 `transcripts.fa`。由 03a 确认组装与外显子拼接。保留所有注释异构体，按转录方向书写。只有 CDS 的模型在 scope 中标明，无法据此判断 UTR。若移动过主参考，需保持两文件配套。
- `../07/07a/mirna_sequences.tsv` 中 DETECTED 且为 S1 或 S2 的完整序列均进入预测。与 `../08/08a/eligibility.tsv` 检查一致性。LOW 和 Cook 未通过不影响预测。各前体、家族、臂或个别样本不另设查询。S1 是主集，S2 仅补充。
- `09a/mirnas.tsv` 中的 `classified_te` 沿用 08a 的 TRUE、FALSE 或 NA。旧版 08a 在跳过 07d 时没有该列，按 NA 传递，不改变查询集合。其余缺失或冲突的必需字段仍会报错。
- 继承本流程针对旧 C 程序的保护范围。成熟序列仅接受可定位 10/11 位的 11–30 nt 无歧义序列，转录本小于 100 万 nt，总数不超过 100 万条。超限停止，不能截短。目标序列可含 IUPAC 碱基，命中覆盖歧义碱基则单列。常规应用仍应遵循上游的植物小 RNA 长度窗口。

## 整合规则

1. `predictions.tsv` 保存每一条原始命中的软件、行号、分数、原坐标、标准坐标和比对串。按 miRNA 3′→5′、转录本 5′→3′ 展示。sRNAminer 的显示列数包括缺口，以靶序列实际碱基数恢复终点。核对输入、位置和方向。不一致者进入 `unresolved.tsv`，不计票。不同软件原分数不能相加或直接排序。
2. 转录本为 1-based 闭区间。从成熟体真实 5′ 端计第 10、11 位，跳过两侧各自的缺口。第 11 位对面的碱基必须是第 10 位对面碱基的直接前一位，中心两对均为 Watson–Crick 时才给出 `anchor`，即第 10 位对面的碱基，代表预测的 3′ 片段 5′ 起点。切割键为 `anchor−1 | anchor`。该定位定义参照 [PAREsnip2 论文](https://academic.oup.com/nar/article/46/17/8730/5051834)。双标准配对是本流程的保守分层选择，非经典配对仍可能有功能。[植物非经典配对实例](https://doi.org/10.1093/nar/gku157)
3. 仅当完整成熟序列、同一转录本和精确 anchor 三者一致时才合票，每工具最多一票。T1 为两款或三款，T2 为一款。相差 1 nt 只标记，不合并。T3 收录已能回查序列但中心出现 G:U、错配、缺口或覆盖不足的区间，按相同序列、转录本及起止坐标汇总。T3 的 `projected_10` 仅描述几何投影，不能作为正式切割坐标。
4. 先定每条序列与每个基因的最强单个位点等级，再按同级票数留出所有并列首位。异构体不能拼票。跨转录本只按染色体、链、切割键两侧基因组坐标识别重复和竞争，保留跨外显子连接。不同成熟序列共享同一键时，在 `shared.tsv` 中列出所有候选，包括 LOW。当前未覆盖未检出序列、S3 和其他未查询的小 RNA。工具间存在相关性，票数不是概率，预测也不等同于实际切割。
5. `09d/guides_by_contrast.tsv` 保留每条序列的每个比较，含无靶标、LOW、UNTESTED。所有关系见 `pairs_by_contrast.tsv`。仅将 08c 的 UP/DOWN 纳入 `priority.tsv`。S1/T1 为正式差异关联，S1/T2 单工具补充，S2/T1–T2 单列，T3 仅探索。重复出现的表达统计量属于同一次序列检验。可选 `../08/08d/all.tsv` 的 clean_depth 对照及 `../08/normalization/stability.tsv` 的逐比较稳定性仅在 09d 标注，11c 用它们判断 P1。SENSITIVE 表示换用 Clean 总量后未保留主判定，CLEAN_ONLY 表示仅在该替代情景达到优先标准。未评估留空。
6. `09d/summary.tsv` 按比较、序列层级和预测层级统计。不同层级的基因或序列可能重复，不能直接相加。后续模块约定见[衔接说明](handoff.md)。

[返回总览](../README.md) · [输入与输出](../docs/inputs-outputs.md) · [Pixi 环境](../docs/pixi.md)
