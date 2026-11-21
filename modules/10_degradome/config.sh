# 10 降解组：本模块参数。run.slurm 与 steps/*.sh 经 scripts/project.sh 自动读取本文件。
# 全工程共用的输入与参数在 config/project.env、config/samples.tsv、config/config.yaml（统一校验）；
# project.env 写了同名项时以 project.env 为准（兼容旧工程配置）。
# 本模块读取的工程配置：MIRNA_THREADS、MIRNA_MEMORY_GB、MIRNA_DEGRADOME_MD5_FILE、degradome_samples.tsv、degradome_adapters.tsv
# 本模块没有额外参数。
