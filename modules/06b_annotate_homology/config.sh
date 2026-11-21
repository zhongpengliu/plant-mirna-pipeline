# 06b 同源分级：本模块参数。run.slurm 与 steps/*.sh 经 scripts/project.sh 自动读取本文件。
# 全工程共用的输入与参数在 config/project.env、config/samples.tsv、config/config.yaml（统一校验）；
# project.env 写了同名项时以 project.env 为准（兼容旧工程配置）。
# 本模块读取的工程配置：config.yaml 的 homology 段（参考库选择、PmiREN 版本与物种）；
# project.env 的 MIRNA_MIRBASE_MATURE、MIRNA_MIRBASE_ORGANISMS、MIRNA_MIRBASE_VERSION、MIRNA_MIRBASE_TAXON、MIRNA_SHARED_ROOT
# 本模块没有额外参数。
