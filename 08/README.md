# 08　植物 miRNA 序列差异表达

[作业与资源](../docs/jobs.md#08-表达检验和稳定性) · [输入输出清单](../docs/inputs-outputs.md) · [Pixi 配置](pixi.toml) · [版本锁定](pixi.lock)

| 开始和交付 | 在 `08/` 目录操作 |
|---|---|
| 初次安装 | `pixi install --locked` |
| 输入 | 核对 07 的双臂序列表、整数矩阵和分层汇总。预先指定可比组及方向。若运行 07d，还需同批 `../07/07a/mirna_loci.tsv`。 |
| 验收 | 09a 使用 `08a/eligibility.tsv`，09d 读取 `08c/all.tsv`。评估 P1 还需要 08d、两项 08f 与 `normalization/stability.tsv`。参照或重复不足时记录未评估。 |

适合每组至少两个独立生物学文库的单因素设计。所有组在每个序列等级中共同拟合。同一成熟体无论多少位点只检验一次。技术重复先在上游合并。配对、区组、批次、多因素和连续变量要按实验设计另建模型。

## 安装和运行

先在本目录验证 R 包实际可用。锁文件检查成功后，Bioconda 的数据包仍可能需要单独补装。

```bash
pixi run --as-is Rscript --vanilla -e 'library(DESeq2); library(apeglm); library(ggplot2); library(pheatmap); packageVersion("GenomeInfoDbData")'
```

若 Pixi 跳过 Bioconda 的安装后脚本，检查 `.pixi/envs/default/bin/.bioconductor-genomeinfodbdata-post-link.sh`。当 R 提示缺少 GenomeInfoDbData 且脚本所列版本为 1.2.13，可在本目录单独补装这个数据包。

```bash
pixi run --as-is env PREFIX="$PWD/.pixi/envs/default" installBiocDataPackage.sh genomeinfodbdata-1.2.13
```

补装使用网络或本地缓存，完成后重试上面的加载检查。用 `pixi run --as-is Rscript --vanilla test_model.R` 检查小型模拟数据。正式分析前按集群调整分区和资源。每次只提交一步，查看对应日志后独立提交下一步。在无 Slurm 环境下，可在同一目录把下列 `sbatch` 换为 `bash`。已有输出目录会阻止重复写入，重做请使用新目录。

| 步骤 | 单独提交 | 完成后查看 |
|---|---|---|
| 08a 输入和过滤 | `sbatch 08a.slurm` | `08a/eligibility.tsv` 全部序列及原因、`samples.tsv`、`contrasts.tsv`、`counts.tsv` |
| 08b 标准化和样本检查 | `sbatch 08b.slurm` | `08b/size_factors.tsv`、`reference_drop_pct.tsv`、`pca.tsv`、`correlation.tsv` |
| 08c 分层差异检验 | `sbatch 08c.slurm` | `08c/all.tsv`、`summary.tsv`、各层的 `*_priority.tsv`、`*_cooks.tsv` 和 R 模型 |
| 08d 敏感性 | `sbatch 08d.slurm` | 替换文库大小参照。需逐一留出时，在提交命令末尾传入要核查的组名。查看 `08d/summary.tsv` 和 `all.tsv` |
| 08e 汇总及绘图 | `sbatch 08e.slurm` | `08e/stability.tsv`、`summary.tsv` 和 PNG 图 |
| 08f 参照方案 | 08b 后单独运行 `pixi run --as-is Rscript --vanilla reference_sets.R` | `reference_sets.tsv`，在看显著性前预设需补充的方案 |
| 08f 逐库留出 | 08c 后运行 `sbatch 08f.slurm samples` | `08f_samples/all.tsv`，默认仅遍历有至少三个生物学重复的组 |
| 08f 更换参照 | 08c 和方案表齐备后运行 `sbatch 08f.slurm references reference_sets.tsv` | `08f_references/all.tsv`，与逐库留出独立 |
| 08g 逐比较汇总 | `sbatch 08g.slurm` | `normalization/stability.tsv`。为 11 的 P1 提供稳定性证据 |

两项 08f 各自完成后，按[参照与留出核查](08f.md)确认每组留出后仍有至少两个生物学重复，每种方案中每库都有至少两条可用参照。已提交情景缺失或报错时，先查日志并保留失败记录。

**需要 P1 时，在 09d 之前完成 08d、08f 和 08g。** `08e/stability.tsv` 是绘图用的基础检查。09d 只读取 08g 的跨情景汇总。缺少充分重复或参照时可省略 08f–08g，保留主分析与可用的 P2–P4 证据。

### 交给 [09](../09/README.md) 的结果

- `08a/eligibility.tsv` 标注每条序列是否进入检验。09a 还从 07a 获取完整序列。只传显著名单会漏掉与其他候选共享切点的序列。
- 09d 读取 `08c/all.tsv`，按 `sequence_id` 与 `comparison` 核对各比较方向。可选的 `08d/all.tsv` 提供 `clean_depth` 情景，`normalization/stability.tsv` 提供跨情景结果。已提供的表若缺行或与主表冲突，应修正源步骤，不能把缺行填为稳定。

### 输入与方向

08a 按样本名核对 07c 的 `S1_reads`、`S2_reads`、`S3_reads` 与 07b 各列的分层总数。项目中若有 `../01-02/release.tsv`，还会对照 PASS 名单、组别和 Clean 数。仅交付 07 的三张表时，组别以 07c 为准，无法从计数判断分组是否真实。重复或错位的列、比较名与方向不符、TE 状态与覆盖矛盾时停止。用 `pixi run --as-is Rscript --vanilla test_handoff.R` 检查模拟交接。

- 使用 `../07/07b/counts.tsv` 的全长同序整数计数，按 `sequence_id` 连接 `../07/07a/mirna_sequences.tsv`，按样本名连接 `../07/07c/summary.tsv`。组名、样本名、比较方向和 Cook 样本按文本读取，保留 `01` 与 `1` 的区别。08b 在模型内给各组使用不同代号。
- `classified_te_overlap` 取自可选的 `../07/07d/arms.tsv`。提供 07d 时，须配套 `../07/07a/mirna_loci.tsv`。以 `duplex_id` 和 `arm` 唯一标识每条臂，核对两表的全部 5p、3p 及对应序列、位点和坐标后，按序列汇总。任一臂与已分类 TE 相交记 TRUE，全部臂已评估且无重叠记 FALSE。跳过 07d 或全表明确未评估记 NA。缺臂、重复、归属不符、混合评估状态或异常覆盖值会停止。TE 不参与差异过滤。
- 默认按矩阵各组第一次出现的顺序两两比较。需要选择比较时，从 [contrasts.example.tsv](contrasts.example.tsv) 复制为 `contrasts.tsv` 并填写两列，表头为 `numerator`、`denominator`。一行一个比较，填写与 07 相同的组名。正 log2FC 表示前组更高。比较方向应在检查差异结果前确定。
- 各层先共用一次预过滤。至少与最小组样本数相同数量的文库达到原始计数 5，可跨组。S1 正式、S2 补充，S3 归档。TEST 表示纳入，LOW 表示不足，ALL_ZERO 表示全零，ARCHIVE 优先标记所有 S3。S2 没有候选通过过滤时只分析 S1。入选层只剩一行、出现空库或离散度无法估计时，先核实参考和样本，不能自动更换模型以取得显著性。

### 如何读结果

1. 过滤后 S1 的全库正计数行用于默认 median-of-ratios。没有这种行时才用 poscounts。参照少于两条时停止。查看每库参照数和移除单一参照后重定中心的相对变化百分数。S2 使用同一套因子，单独估计离散度。PCA 和样本相关性使用 S1 的 VST，`blind=FALSE`。怀疑整体同向变化时，没有外源或独立稳定参照就只能讨论相对变化。
2. DESeq2 的设计为 `~group`，Wald 双侧检验零效应。保留默认 Cook 标记，不替换计数，不再做自适应独立过滤。每个等级、每个比较独立 BH 校正，分母固定为该等级 08a 入选数。不能将各层、各比较的并集解释为一个 5% FDR 集合。
3. `log2FC` 和 `SE` 是未收缩估计及其标准误。`shrunk_log2FC` 和 `posterior_sd` 是用分母组作参照、按系数进行 apeglm 收缩后的估计和后验标准差。P 值取自原始 Wald 对比。`significant` 表示 padj < 0.05，`priority` 另要求收缩后绝对 log2FC ≥ 1。后者是效应量筛选，未直接检验真实差异是否超过两倍。
4. `call` 中 UP、DOWN 为重点差异，FDR_ONLY 为仅达到统计标准，NS 为未显著，UNTESTED 查看 `status`。COOK 表示异常影响，ALL_ZERO 表示该子集全零，ZERO_BOTH 表示比较双方均无读数，NO_TEST 表示其他不可检验。NO_SHRINK 标记缺失收缩值的显著项。NA 不能读成无差异。Cook 列表示符合标记条件的组中最大值对应的样本，并不自动构成剔除依据。
5. 08d 的 clean_depth 仅将因子改为各库所有 Clean reads 数除以几何均值，仍输入原始计数。指定一个或多个待核查组时，每组至少三个文库，对组内每个样本分别留出，其余库的原始标准化因子不变。每次重估离散度和系数，`fit_type` 记录实际趋势形式。两重复的组不参与默认 Cook 标记。另以去掉整组后的剩余组核对不涉及该组的比较。
6. `delta_log2FC` 表示相对主分析的未收缩效应变化。结合标准误、方向和 Cook 原因判断。`loo_kept` 计数同方向仍达重点标准的留出次数，`all_checks` 需主分析达标、Clean 参照同方向达标且至少做过一次留出、每次留出均同方向达标。排除整组属于额外诊断。没有做留出时查看 `loo_n=0`，此时不解释 `all_checks`。这些列用于追溯，主分析名单不据此删改。

本模块按序列检验。保留同源家族、位点分级、重复来源等注释。表达变化本身不能证明某个基因组拷贝、候选 miRNA 的加工机制或某条靶基因关系。

[返回总览](../README.md) · [输入与输出](../docs/inputs-outputs.md) · [Pixi 环境](../docs/pixi.md)
