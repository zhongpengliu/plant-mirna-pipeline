# 10　降解组的定位与切割证据

[作业与资源](../docs/jobs.md#10-降解组核验) · [输入输出清单](../docs/inputs-outputs.md) · [Pixi 配置](pixi.toml) · [版本锁定](pixi.lock)

| 开始和交付 | 在 `10/` 目录操作 |
|---|---|
| 初次安装 | `pixi install --locked --all` |
| 输入 | 每行登记一份独立降解文库，使用对应的接头信息、09a 全部查询与转录本、09c 切点和配对表。先核实 10c 查询长度与 Workbench。 |
| 验收 | `10e/summary.tsv` 须覆盖每个登记文库。峰按 `library + genomic_bond` 计，候选表保留全部解释。将 10d 峰数据和 10e 证据一并留给 11–12。 |

从 10 目录执行。需要同一版本的 `../09/09a/{mature.fa,mirnas.tsv,transcripts.fa,transcripts.tsv}` 和 `../09/09c/{sites,pairs}.tsv`。查询覆盖 09 的全部成熟序列，不能用差异名单代替。**先核对 09a 中的查询长度。** 10c 只接受全部落在 19–24 nt 的查询，有超范围序列时会停止，不会静默删除。

## 准备

从 10b 开始，逐库核对库名、分组、接头、UMI 和结构。保留 10b 的单库 `summary.tsv`，10e 会对照 10c 标签种类数，并按 09a 的外显子坐标回查 09c 的精确切割键和每对关系的位点数。核对失败时停止，检查是否混入了其他批次或版本的表格。ID 和坐标核对无法发现所有同名同坐标的参考替换。

降解库可仅覆盖部分组，组名须出现在 `08/08a/samples.tsv`。11b 还会检查没有参与当前比较的组。这些库可保留在 10 的完整结果里，不参与该比较的关系评级。

- 用 `pixi install --locked --all` 安装默认和 qc 环境。默认环境提供 Python 3.12、Java 8、Bowtie 1 和 ViennaRNA，qc 环境提供 FastQC、fastp 和 MultiQC。
- 从 [workbench.example.txt](workbench.example.txt) 复制为 `workbench.txt`，填入单行 UEA Workbench 4.7_update 解压目录，允许以 `~/` 开头。需要自行准备 `ServerWorkbench.jar`、`data/default_params/paresnip2_allen.cfg`、完整的 `data` 与可执行的 `ExeFiles`。模板不含第三方安装包。10c 申请 16 核和 128 GB，Java 堆上限 96 GB。更改资源时也要核对程序参数。
- 从 [libraries.example.tsv](libraries.example.tsv) 复制为 `libraries.tsv`。示例接头只作格式说明。一行一份生物文库，使用互异库名和文件名。逐库核对方向。本版接受从降解产物 5′ 起点开始的单端 FASTQ。adapter 填已核实的 3′ 序列或已剪切的 REMOVED。structure 为 CONFIRMED 或 UNCONFIRMED，umi 为 NONE 或 UNKNOWN。确有 UMI 或前缀时，先按试剂盒规范单独处理，不能当作普通标签计数。未知结构只作带限制的探索。
- `pixi run --as-is python -B -m unittest -v` 可独立测试链方向、跨外显子坐标、标签分组、候选竞争、邻近锚点及峰分级。

## 独立作业

`A1` 是示例，请用 `libraries.tsv` 的 `library` 列替换。标注库名的步骤对每个登记文库各提交一次。每轮逐库核对文库名、分组、日志和退出状态。索引、MultiQC 和 10e 为全批任务，各提交一次。

| 提交命令 | 前提 | 完成后检查 |
|---|---|---|
| `sbatch 10a.slurm A1` | 每库原始 FASTQ | 10a/A1 的原始与清洗 FastQC、fastp、summary.tsv |
| `sbatch 10a_multiqc.slurm` | 所有库完成 10a | 10a_qc/multiqc_report.html，每库应有两份 FastQC |
| `sbatch 10b_index.slurm` | 09a 的 `transcripts.fa`，可与 10a 分开准备 | 10b_index 的 Bowtie 索引 |
| `sbatch 10b.slurm A1` | 本库 10a 和索引 | 10b/A1 的长度、标签、全部比对及日志 |
| `sbatch 10c.slurm A1` | 本库 10b、09a 全部查询及 Workbench | 10c/A1/official 的 CSV 和 align、引擎日志与配置 |
| `sbatch 10d.slurm A1` | 所有库完成 10c，且 09c 的 `sites.tsv` 齐备，再逐库提交 | 10d/A1 的 mapping、endpoints、tag_hits 和 profiles |
| `sbatch 10e.slurm` | 所有库完成 10d | 10e/summary.tsv、degradome_evidence.tsv、cleavage_sites.tsv、cleavage_candidates.tsv |

脚本发现已有输出会停止。10c 额外核对 Java 内部错误、有效输入数与记录结构。10d 双向比对全部标签位置和丰度，需要保留 10b 的 hits.bwt 和 10c 的 align 至核验结束。Bowtie 输出第七列只用于诊断，定位数由全部实际命中计算。默认需 GNU sort 及可用临时空间。

**交给 [11](../11/README.md) 与 [12](../12/README.md)**　以 `10e/cleavage_sites.tsv` 的 `library` 和 `genomic_bond` 查峰，以 `10e/cleavage_candidates.tsv` 查可解释该峰的候选，以 `10e/degradome_evidence.tsv` 查软件记录。保留 10d 各库的峰数据供 12 展示。`record_id` 仅在本次输出内追溯，跨运行需按文库、成熟序列、转录本和切点对齐。

**验收范围**　对照 `libraries.tsv` 核对 `10e/summary.tsv` 的文库与分组。关键区别是同一标签可以有多个定位，同一切割键也可对应多个成熟序列。前者核对全部命中和唯一支持，后者在候选表保留所有解释。不要从候选表按行相加恢复峰高。

## 固定口径

1. fastp 指定 3′ 接头，Q15 以下占比限制 40%，N 为 0，最短 15 nt，关闭 poly-G 自动修剪，不截 5′ 端、不按相同序列去重。10b 仅保留至少 16 nt 的 ACGT 标签。折叠记录带原始丰度。Bowtie 使用 `-f -v 0 -a --norc` 对全转录本进行正向比对。
2. PAREsnip2 单库搜索，保留原始标签频次。成熟序列长度限 19–24 nt，降解标签按本库实测范围。Allen 规则、罚分 ≤ 4、MFE 比 ≥ 0.7、名义 P ≤ 0.05、类别 0–3。软件 P 值未经全搜索空间的多重校正。请勿只对输出的显著行再做 BH 并声称全局 FDR。查询 FASTA 每条成熟序列一次，不把工具显示的查询丰度当表达量。
3. 转录本位置为从 1 开始的切割产物 5′ 起点。按染色体、链、上游碱基、起点确定基因组切割键，可跨外显子。所有命中归入同一基因同一键才给唯一支持 U，多异构体只计一次。跨基因、同基因多起点或上游不明确分别登记。W 按不同起点等分，起点有多个可能上游时不分配至具体键。U 为主要证据，W 只核查歧义。唯一定位的范围限于当前参考转录本。
4. 软件记录按成熟序列、转录本和精确位置回查 T1/T2。E1 要求类别 0/1、U ≥ 2 且 U 仍为该转录本最高峰或并列最高峰。E2 为其余精确且 U > 0 的记录。E3 表示缺唯一支持或缺精确锚点。相邻 1 nt 和仅区间覆盖不会升级。E0 为可评价却未检出，NA 为无适用文库。
5. 基因组键表每库每键一行。候选表按查询集合列出单一候选、同家族共享或其他多候选。共享峰不能重复归给各条 miRNA。勿将转录本峰、候选表或组间比较中的读数累加。只用一个降解库代表每组时，不检验组间切割强度。

[PAREsnip2 方法](https://academic.oup.com/nar/article/46/17/8730/5051834) · [Bowtie 1 参数](https://bowtie-bio.sourceforge.net/manual.shtml)

[返回总览](../README.md) · [输入与输出](../docs/inputs-outputs.md) · [Pixi 环境](../docs/pixi.md)
