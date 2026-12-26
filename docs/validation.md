# 小型测试与验证范围

## 复现小型测试

使用干净副本，先按 [Pixi 指南](pixi.md) 安装相应环境，再进入下表目录。每条命令独立执行。Python 测试使用标准库的 unittest，R 检查以非零退出码表示失败。测试中包含预期触发的异常，例如故意损坏的 FASTQ，需结合最终断言及进程退出码判断。

| 目录 | 单独执行的命令 | 重点 |
|---|---|---|
| `01-02/` | `cp -n library_profile.example.toml library_profile.toml` | 先准备默认配置，测试不会写入你的项目数据 |
| `01-02/` | `pixi run --as-is -e mirna-qc python -B -m unittest discover -s tests -t . -v` | 原始输入、抽样、边界、剪切、隔离与逐条核验 |
| `01-02/` | `pixi run --as-is -e mirna-qc python -B tests/check_mixed.py` | 另在六核计算节点运行，临时生成混合文库并调用真实工具 |
| `03a/`、`03b/`、`03c/`、`03d/` | 每个目录分别运行 `pixi run --as-is python -B -m unittest -v` | 参考结构、数据库、来源注释、跨类群诊断 |
| `04/` | `pixi run --as-is -e mirna-core python -B -m unittest -v` | 工具输出解析、方向、坐标与候选集合 |
| `05/`、`06/`、`07/` | 每个目录分别运行 `pixi run --as-is python -B -m unittest -v` | 窗口、边界、分级、多拷贝精确计数、重复注释 |
| `08/` | `pixi run --as-is Rscript --vanilla test_model.R` | BH 分母、方向、零计数及重复数差异 |
| `08/` | `pixi run --as-is Rscript --vanilla test_normalize_check.R` | ratio 与 poscounts、相对尺度、家族匹配 |
| `08/` | `pixi run --as-is Rscript --vanilla test_stability.R` | 缺情景、错方向、重复行、跨情景一致性 |
| `09/`、`10/`、`11/`、`12/` | 每个目录分别运行 `pixi run --as-is python -B -m unittest -v` | 切点、共享、文库归属、背景、分级、报告和防覆盖 |

## v2.14.0 发布核对

- 在 Linux x86-64 上使用 Pixi 0.82.0 和本地包缓存验证工作区。08 按文档补齐了 Bioconda 数据依赖。检查 miRDeep-P2 与 miRador 补丁的适用性，并在独立目录构建 psRobot 靶标程序。
- 用本地公开 Rfam 归档测试家族选择和合并，核对解压后的 FASTA、家族表及汇总表。已验证 04 的独立 Bowtie 1 建索引步骤。
- 运行 01–12 的 Python 单元测试、三组 R 检查和单独的混合文库测试。合成测试覆盖空结果、异常输入和已有输出的保护。
- 使用已冻结的中间表和完全相同的参照排除方案，从 08g、09d、10e、11a–11c 到 12a 分别回放。逐文件比较输出表。另行测试通用 12b 离线页面的图表、定位、筛选、导出和窄屏显示。
- 检查公开目录中的配置、代码语法、文档相对链接、锁文件和报告模板。真实分析表与离线报告不随版本发布。

## 结果能说明什么

回放检验的是**同输入、同规则的输出一致性**。使用者自行指定的额外参照方案不同，稳定性结论也可能不同。本次发布未从原始测序文件全量重跑全部预测器，未验证其他物种、所有试剂盒、所有参考版本或所有硬件。外部下载与访问权限需按实际环境核实。

若更换物种，先检查接头和建库结构、保守序列面板的覆盖、组装及 GFF3、基因 ID 和功能注释范围，再用少量可追溯的输入验证软件接口。正式差异分析仍需符合实验设计的生物学重复。

[返回首页](../README.md)
