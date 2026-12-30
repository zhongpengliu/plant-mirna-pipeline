# 03d · 植物 small RNA 的跨类群异常调查

[作业与资源](../docs/jobs.md#03d-跨类群诊断) · [输入输出清单](../docs/inputs-outputs.md) · [Pixi 配置](pixi.toml) · [版本锁定](pixi.lock)

| 开始和交付 | 在 `03d/` 目录操作 |
|---|---|
| 初次安装 | `pixi install --locked` |
| 输入 | 可选。需要原样本表、PASS 文件、03b 完整 miRBase 及 03c 证据。只有植物条目的库不能估计跨类群匹配。 |
| 验收 | 先核对 `counts/audit.tsv` 的覆盖分母，再读 `comparison/rates.tsv` 和 `profiles.tsv`。来源不可辨时保留未知标记，诊断不自动改写放行表。 |

这个可选模块调查植物样本与动物 miRNA 参考的匹配及来源差异。只读数据。输出用于判断是否有某一技术来源特别异常。同一文库的多个 Run 仍属于同一个生物学重复。

## 输入

**使用范围**　可从 03c 主线旁路运行。先在 `counts/audit.tsv` 核对读段覆盖，再将 `comparison/rates.tsv` 的比例和 `comparison/profiles.tsv` 的表达构成一起读。原始读段名缺少来源信息时，保留可判断的层级。仅凭一类参考的命中比例无法认定污染。04 无需等待此模块。

- `../01-02/samples.tsv`、`../01-02/release.tsv` 和其中 PASS 行的 Clean FASTQ。与 03c、04 共用[放行核对](../01-02/README.md)。若有 `02c_retention/read_fates.tsv`，同时复核来源总数。
- `../03b/database.toml` 的 miRBase 完整成熟体库和同版本物种表。仅含植物记录的 FASTA 无法完成动物来源调查。依据 `clade=Metazoa` 取动物序列。
- `../03c/annotation/sources.tsv.gz` 和 `summary.tsv`。样本列和 release 放行顺序须相同。
- 选做 1 处替换核查时需有 03a 的 `01_genome/genome`、03c 的 `index/reference` 两个 Bowtie 1 索引，以及 03b 的 `miRNA/mature.fa`、`miRNA/star.fa`。关注家族的比较会读取 03b 的 `miRNA/annotation.tsv`。

## 运行

在 Linux x86-64 的 03d 目录使用 `pixi install --locked`，可运行 `pixi run --as-is python -B -m unittest -v`。本地 Slurm 分区和内存按实际配置调整。目录已存在会拒绝覆盖。各项独立提交，上一项成功后再选择下一项。

| 顺序 | 命令 | 结果 |
|---|---|---|
| 1 | `sbatch 01_count.slurm` | 查看 counts/audit.tsv、source.tsv、markers.tsv、sequences.tsv 和分索引、Tile、长度表 |
| 可选 | `sbatch near.slurm` | 查看 near/evidence.tsv。仅检查第 1 步写出的 animal.fa。无待查序列时正常结束，日志注明原因，不生成证据表 |
| 2 | `sbatch 02_compare.slurm` | 查看 comparison/rates.tsv、focus.tsv、profiles.tsv、panels.tsv、animal_families.tsv 和 cores.tsv。至此结束 |

第 1 步可加以下独立输入。使用有表头的制表符分隔文件。常规运行无需任何历史结果。

- `--focus focus.tsv`（从 [示例](focus.example.tsv) 复制并填入目标序列） 以 name、sequence 指定要单列的序列，名称和序列各自唯一。示例仅为合成序列，使用前换为预先指定的成熟体。没有观察到的关注序列在 source.tsv 为零，focus.tsv 仅列出本批至少出现一次的序列。名称含 miR 编号时，另按 03b 标签屏蔽同编号家族，比较剩余序列的组成。
- `--extra features.tsv` 以 feature_id、sequence 指定旧版的独立完整序列。只比对序列本身。不会复现旧版前体窗口计数。
- `--cores detailed.tsv` 读取已有 miRTrace 明细中的 SEQ、CLADE、FAMILY_ID。只支持唯一对应谱系和家族的前 20 nt 核心。Clean reads 中的前缀匹配仅作旁证，没有重新运行 miRTrace。[原始方法](https://pmc.ncbi.nlm.nih.gov/articles/PMC6280396/)

**输出边界**　按 `sample` 对照 [03c](../03c/README.md) 各库总量。`UNKNOWN` 只表示读段头不足以区分某个来源。没有待查序列、未选择 `near.slurm`、作业失败三种情况应分开看日志。[04](../04/README.md) 始终读取原放行清单。

## 计数与判读

1. FASTQ 头前四项按仪器、Run、Flowcell、Lane 联合分层。无相应字段时保留为 UNKNOWN，跳过其来源间比较。索引取头部注释字段，仅描述分布，不能据此还原原始双索引。基因组、主参考未命中、成熟体、星形链和各追踪序列分别与 03c 对账。完整序列按方向和全长匹配，不去重，不改变质量或末端。稀疏表 sequences.tsv 中未出现的组合为零。多重比对或多个物种别名不增加计数。
2. animal 指无 03c 主参考精确匹配、但与动物成熟序列全长相同的 reads。shared 表示动物库与 03c 任一主参考均命中，单列。strict 进一步要求核组装、03c 其他 RNA 及可选叶绿体、等长植物成熟体和星形链在允许一处替换后仍无匹配。核组装等两份索引用 [Bowtie 1](https://bowtie-bio.sourceforge.net/manual.shtml) 的双链全长 `-v 1 -k 1 --best` 询问有无匹配，植物成熟体和星形链按正向逐位替换检查。strict 为 NA 表示无相关复核结果。三项都不能直接给出污染率。
3. mature 为完整植物成熟体参考匹配。plant_panel 要求同时命中核基因组，且无已知 ncRNA 双向匹配、整条叶绿体匹配、动物库同序或任一位置 TE 交集。有多核位置仍保留。缺 TE 或叶绿体参考时，对应证据不可评估，无法排除这类来源。该子集用于组成诊断，不能替代本物种发夹、双臂及加工证据。without_focus 仅对该子集做敏感性比较。family 是按标签编号归并的描述，多编号并列，避免同一 read 重复计数。
4. clean_RPM 使用各来源全部 Clean reads，panel_pct 使用各来源 plant_panel 总量。profiles.tsv 的 TV 为集合内部两组相对频率逐项绝对差之和的一半，范围 0–1，越小越相似。log_rpm_r 为该集合内每百万份额加 1 取 log2 后的 Pearson 相关，排除双零。低计数、组成差异和深度会影响相关性。无有效分母或方差时相应指标记 NA。
5. 分别比较同一样本不同来源、同一来源不同样本。对前者按实测读数合池，保持两个来源各自深度，固定种子 1623，无放回随机分配 500 次。split025、split50、split975 为仅考虑读数随机分配时 TV 的分位数，未考虑 PCR 依赖性、建库或生物变异。不能用作生物学显著性检验、污染率区间或自动剔除阈值。

同一组的其他样本需单独查看。没有受影响 Run 的独立证据时，避免按 Run 删除数据。用建库和拆样记录确定混入环节。出现异源信号也不自动把样本标为失败。全量来源字典的内存需求随不同序列总数增长，按实际规模调整。

[返回总览](../README.md) · [输入与输出](../docs/inputs-outputs.md) · [Pixi 环境](../docs/pixi.md)
