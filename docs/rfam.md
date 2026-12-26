# 从 Rfam 原始归档准备两类输入

**需要哪些文件取决于已有资源。** 有配套的去重 FASTA 和三列家族表，可直接按 [03b](../03b/README.md) 运行 `rfam.slurm`。已有兼容的四类 ncRNA 小索引，可直接填写 [04 资源表](../04/resources.example.toml)。只有索引时无法恢复 03b 需要的家族来源。

| 用途 | 输入 | 作用 |
|---|---|---|
| 03b → 03c | 带全部家族标签的去重 FASTA 和家族清单 | 标注序列来源，一条序列可有多个解释，保留原计数 |
| 04 的 miRDeep-P2 | 四类 ncRNA 的 Bowtie 1 小索引 | 仅用于该预测软件内部。不可将 03c 混合来源索引作为替代 |

## 1　选家族

以下以 [Rfam 15.1 归档](https://ftp.ebi.ac.uk/pub/databases/Rfam/15.1/) 为例，文件组织见 [Rfam FTP 说明](https://docs.rfam.org/en/latest/ftp-help.html)。从流程根目录进入 `03b/`，以已安装的默认 Pixi 环境为准。若项目已有配置，保留原件并核对路径。

```bash
cp -n database.example.toml database.toml
mkdir -p inputs/Rfam/fasta_files
```

把同一发布版的 `database_files/family.txt.gz` 放到 `inputs/Rfam/family.txt.gz`。单独执行以下命令。

```bash
pixi run --as-is python -B rfam_input.py select
```

核对 `inputs/Rfam/rfam15_1_selected_families.tsv`。沿用旧版四类范围，取 family 表第 16 列大于零、第 19 列为 Gene 下 rRNA、tRNA、snRNA（含其 snoRNA 子类）或 ribozyme 的条目。输出无表头，三列为家族号、原始记录数、类型。更换 Rfam 版本时先确认列定义，更新配置里的版本和路径。

## 2　准备各家族 FASTA 并去重

按清单第一列从同版 `fasta_files/` 取得 `RFxxxxx.fa.gz`，每个家族一份，放在 `inputs/Rfam/fasta_files/`。已有镜像可直接把 `database.toml` 中的 `fasta_dir` 指向该目录。以下是联网机器用 GNU Wget 下载缺失文件的示例，使用前确认版本、存储额度和联网许可。

```bash
awk -F '\t' '{print "https://ftp.ebi.ac.uk/pub/databases/Rfam/15.1/fasta_files/" $1 ".fa.gz"}' inputs/Rfam/rfam15_1_selected_families.tsv \
  | wget --no-clobber --directory-prefix=inputs/Rfam/fasta_files --input-file=-
```

下载完整后再提交 `sbatch rfam_input.slurm`。程序核实家族表，将碱基转为大写，U 转 T，非 ACGTN 转 N。用 GNU sort 按序列去重，跨家族共享的序列只占一条记录，标题用逗号连接所有 `家族号;名称`。临时排序需要可写磁盘空间。输入缺失、压缩损坏或目标已存在会停止。

核对 `database.toml` 中 `rfam.fasta` 对应的 `.fa.gz`，然后单独提交 `sbatch rfam.slurm`。检查 `rfam/summary.tsv`、`families.tsv`、`rfam.fa.gz`。此处仍未运行 03c，也未改变任何样本。

## 3　按需准备 miRDeep-P2 索引

在 `04/` 安装 [Pixi 环境](pixi.md)，确认 `../03b/rfam/rfam.fa.gz` 只含以上四类。单独执行 `sbatch 00_rfam_index.slurm`。在 `resources.toml` 里填写 `rfam_index = "rfam_index/rfam_index"`，不带分卷号和后缀。检查六个非空 `.ebwt` 文件。该入口要求小索引，若产生 `.ebwtl`，先核对家族范围和软件兼容性。

本步骤不准备 03b 的核基因组 rRNA 预测模型。Infernal 仍需 [03b 说明中的四个 CM 文件](../03b/README.md)。
