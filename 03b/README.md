# 03b · 植物 small RNA 参考库

[作业与资源](../docs/jobs.md#03b-小-rna-参考库) · [输入输出清单](../docs/inputs-outputs.md) · [Pixi 配置](pixi.toml) · [版本锁定](pixi.lock)

| 开始和交付 | 在 `03b/` 目录操作 |
|---|---|
| 初次安装 | `pixi install --locked` |
| 输入 | 按 `database.toml` 准备 miRBase、PmiREN、Rfam 和四个 CM 模型。物种特异参考使用 03a 已核实的核组装。 |
| 验收 | 按 `check/databases.tsv` 核对角色、版本、基数和文件。将 `miRNA/` 的三类 FASTA 与 `annotation.tsv` 保持配套。`shared.tsv` 是多来源审查入口，重叠序列仍进入 03c。 |

本模块只处理参考文件。每次从 03b 目录单独提交一个作业，查看输出后再选择下一项。不会处理样本、修改 Cleandata、删除 reads 或运行下游分析。

`trna.slurm` 在同一 Pixi 环境查找 `EukHighConfidenceFilter` 并显式调用 `perl -w`，避免部分 Linux 节点把脚本首行的解释器与参数当成一个文件名。保留扫描与分级参数，须检查 `trna_scan/nuclear.out` 后再建表。

## 准备

**作业依赖**　核对 `database.toml` 与 03a 的 `01_genome/` 后，miRNA、Rfam、tRNA 扫描和两种 rRNA 扫描可以分别提交。tRNA 构建等本类扫描完成，rRNA 构建等两项结果齐全。最后用 `check/databases.tsv` 查各库，用 `check/shared.tsv` 查跨类重叠。保留各库原始对应表，移交 03c 时不按重叠名单删序列。

- Linux x86-64 和 Slurm。在 03b 目录执行 `pixi install --locked`。用 `pixi run --as-is python -B -m unittest -v` 运行小型测试。较大计算只在计算节点运行。脚本头部给出 CPU、内存和时限。
- 核基因组和配套索引来自 `../03a/01_genome/genome.fa`、`genome.fa.fai`，适用于同一套未压缩的核基因组。先核实 GFF3 的第三列及生物类型字段，并检查是否另有同组装的非编码 RNA 注释。已有可靠参考时可以对照或复用，缺失时使用下面的预测分支。不要把不同物种或组装的坐标移植到这里。
- 将 [database.example.toml](database.example.toml) 复制成 `database.toml`，填入本地数据路径并核对版本。输出目录已存在时停止。若需比较另一批输入，另建工作目录，保持原结果不动。检查 Slurm 作业的结束状态与日志。作业中断可能留下部分文件。
- 同一版本的 `miRNA/` 和 `rfam/` 可跨项目原样复用。在新目录放入这两份已经核验的库并注明版本即可跳过对应的建库作业。本物种参考必须单独核对。

## 03b-1　植物 miRNA

提交 `sbatch mirna.slurm`。查看 `miRNA/summary.tsv`、`issues.tsv` 和 `annotation.tsv`。

| 输入 | 说明 |
|---|---|
| miRBase 的成熟体和前体 FASTA | 来自同一版本的 [下载页](https://www.mirbase.org/download/)，首行应以大于号开头。不要把 HTML 预览存成 FASTA |
| mirbase_species.tsv | 从 [物种树](https://www.mirbase.org/browse/) 整理的前缀、物种、类群，另含历史前缀 meu。只选 Viridiplantae。未知前缀按唯一完整学名复核，无法确定时停止。可配置旧植物子集比较增删 |
| PmiREN 3.1 | 使用[原始归档](https://zenodo.org/records/23050338)内 FTP_download/miRNA_info 各目录的 *_basicinfo.tsv。按 PmiREN_ID 关联三类序列。更换版本时核对表头、物种及排除清单 |

序列转大写并统一 U 为 T。mature.fa、star.fa、hairpin.fa 分别按完整序列去重。编号仅在同一建库结果内有效。annotation.tsv 保留每个编号的所有来源和原始标签。PmiREN 的 accession 为该行位点号，label 为相应产物名。无星形链或前体的占位符不写入 FASTA。错列或含非核酸字符的记录单列。保留真实的 IUPAC 简并符号。

miRBase 的前体关联按同物种名称和成熟体全长包含关系推定，名称处理 5p、3p、同臂产物编号和前体副本后缀。多个匹配全部保留。未能对应时保留成熟序列并留空关联。miRBase 的 3p 和 5p 均保留在来源定义的成熟体集合中。单列 star.fa 来自 PmiREN 明示的星形链记录。不得按臂别推测主次，亦不能把两个库的相同记录当成独立验证。

## 03b-2　其他 ncRNA 与本物种参考

若手里只有原始家族文件，先按 [Rfam 输入准备](../docs/rfam.md) 选定家族并下载各家族 FASTA。确认齐备后，从本目录单独执行 `sbatch rfam_input.slurm`。核对去重输入与 `database.toml` 的路径后再提交 `rfam.slurm`。若已有合规的去重输入，省略合并作业。

| 独立作业 | 输入和输出 |
|---|---|
| `sbatch rfam.slurm` | 将带家族标签的去重 Rfam 子集整理为 rfam/rfam.fa.gz、families.tsv 与 summary.tsv |
| `sbatch trna.slurm` | 用 tRNAscan-SE 真核模型扫描全组装，保留原始输出和 EukHighConfidenceFilter 全部标签。查看 trna_scan/nuclear.log。为兼容超长单行 FASTA，在新目录按原顺序换行，额外占用约一份基因组空间 |
| `sbatch trna_build.slurm` | 在上一项成功后提交。与 scan.fa、scan.ss 逐区间比对。对高可信记录按链去内含子并核对 GFF3 外显子。保留 tRNA/loci.tsv、补尾前的 spliced.fa 和处理 3′ CCA 后的 species_tRNA.fa |
| `sbatch rrna.slurm` | 用 Infernal、四个 Rfam 模型和各自 GA 阈值独立搜索双链，查看 rrna_scan/search.txt 与 hits.tbl |
| `sbatch rrna_hmm.slurm` | 用 Barrnap 真核模式和 nhmmer 查找对应区域。完整及部分命中见 rrna_hmm/euk.gff3 |
| `sbatch rrna_build.slurm` | 两项 rRNA 扫描成功后提交。主序列见 rRNA/species_rRNA.fa，全部 CM 命中及分级见 rRNA/loci.tsv，汇总见 rRNA/summary.tsv |

tRNA 的末端可能恰好拼出 CCA。仅当预测受体茎后至少有四个未配对碱基，且最后三位为 CCA，才按已含成熟尾处理。其他纳入的序列补 CCA。这里没有推断其他末端加工或碱基修饰。方法背景见[植物 tRF 参考构建](https://academic.oup.com/database/article/doi/10.1093/database/bay063/5043071)和[受体茎与 CCA 的位置](https://pmc.ncbi.nlm.nih.gov/articles/PMC5143459/)。

Rfam 输入约定为原流程的去重 FASTA，标题使用 `RF00001;5S_rRNA` 格式，多组家族用逗号分开。配套清单为无表头三列 TSV，依次为家族号、原库记录数、Rfam 类型。保留 rRNA、tRNA、snRNA 及其 snoRNA 子类、ribozyme，排除 miRNA。新 FASTA 的竖线前是唯一编号，后面是全部家族号。旧索引不能与新编号混用。

四个模型文件放在 models/。可从 Rfam 获取 [5S](https://rfam.org/family/RF00001/cm)、[5.8S](https://rfam.org/family/RF00002/cm)、[真核 SSU](https://rfam.org/family/RF01960/cm)、[真核 LSU](https://rfam.org/family/RF02543/cm)，分别以家族号命名并保留 .cm 后缀。核对 cmstat、版本与 GA 值。Barrnap 的 28S 名称在此归入 LSU，适用于植物常称的 25S 或 26S。两种方法使用的模型可能有共同来源。

内存需求会随组装和重复序列而变。可在提交时用 `sbatch --mem=64G rrna.slurm` 留出余量，不改变模型和筛选参数。

近全长 rRNA 主参考采用保守工作值。CM 未标记截断，模型跨度至少 90%，序列长度为模型长度的 90%–110%，不含简并碱基。同类、同链的非 partial HMM 命中须分别覆盖两个区间的至少 80%。这些工作值用于选择参考序列，不能证明成熟端点、表达、实际拷贝数或功能。所有候选和单方法结果保留在原表。核基因组组装可能缺失重复区域或含细胞器同源片段。坐标统一为 1-based 闭区间。

### 可选的叶绿体参考

若有同种可靠的叶绿体 GenBank XML，单独执行 `pixi run --as-is python -B plastid.py 文件.xml '物种拉丁学名'`。仅适用于单条记录，按 GBInterval 的转录顺序拼接完整 tRNA 和 rRNA，生成 plastid/。不完整及假基因条目跳过。保留原注释边界，不直接补 CCA，故部分含非模板尾的叶绿体 tRNA 片段可能无法全长匹配。外部参考与样本的材料差异需要记录。核与叶绿体序列分开标记。线粒体的处理视可靠注释而定。

## 03b-3　核验后停止

在必需库完成后，单独执行 `sbatch check.slurm`。已准备叶绿体时使用 `sbatch check.slurm --plastid`。以下四份结果供核验。

- `check/databases.tsv` 列出库、版本、不同序列数和路径，均相对 03b 目录。
- `check/summary.tsv` 按不同成熟序列数统计同向、反向与仅反向命中。all 行跨库去重。同一序列可出现在正反两类。
- `check/shared.tsv` 每个有重叠的成熟体一行，列出序列及正反向来源。Rfam 给出类别和家族号，其余来源使用数据库清单中的名称。按 mature_id 查询 miRNA/annotation.tsv 的 sequence_id 可找回原始名称。
- `check/overlaps.tsv.gz` 保留每个命中、方向和目标序列内坐标。要求完整成熟序列无错配地包含在同一条参考中，简并碱基不充当通配符。这里不检验截短片段、错配或修饰导致的序列变化。

库间共享只标注来源歧义。后续须结合样本表达、基因组位置和产生特征判断类别。禁止据此直接排除 miRNA、siRNA 或其他 ncRNA 片段。本步骤在此结束。

**交接检查**　把 `check/databases.tsv` 与对应 FASTA、注释表一起交给 [03c](../03c/README.md)。保留 `miRNA/mature.fa` 与同一批 `miRNA/annotation.tsv` 供 [06c](../06/README.md) 核对同源标签。需要在 04 新建 miRDeep-P2 索引时，另按 [Rfam 说明](../docs/rfam.md) 使用 `rfam/rfam.fa.gz`。参考序列有重叠时保留各自来源。

[返回总览](../README.md) · [输入与输出](../docs/inputs-outputs.md) · [Pixi 环境](../docs/pixi.md)
