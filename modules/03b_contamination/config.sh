# 03b Rfam/TE 污染标记：本模块参数。run.slurm 与 steps/*.sh 经 scripts/project.sh 自动读取本文件。
# 全工程共用的输入与参数在 config/project.env、config/samples.tsv、config/config.yaml（统一校验）；
# project.env 写了同名项时以 project.env 为准（兼容旧工程配置）。
# 本模块读取的工程配置：MIRNA_RFAM_FASTA、MIRNA_TE_GFF
# 输入默认 05 的 results_v3/01_sources.tsv；正常由 05 的第 02 步调用。
