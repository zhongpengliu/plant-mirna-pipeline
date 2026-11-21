# 01c 原始数据（阶段 01）miRTrace 专项质控：本模块参数。run.slurm 与 steps/*.sh 经 scripts/project.sh 自动读取本文件。
# 全工程共用的输入与参数在 config/project.env、config/samples.tsv、config/config.yaml（统一校验）；
# project.env 写了同名项时以 project.env 为准（兼容旧工程配置）。
# 本模块读取的工程配置：MIRNA_OUTDIR、MIRNA_THREADS（作业内以 SLURM_CPUS_PER_TASK 为准）、samples.tsv、
#   01b 的 library_structure.json（协议与各样本接头）、config.yaml: mirtrace（species / expected_clade / heap_mb / custom_db_folder）
# 本模块没有额外参数。
