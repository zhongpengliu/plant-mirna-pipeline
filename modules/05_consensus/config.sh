# 05 四软件共识：本模块参数。run.slurm 与 steps/*.sh 经 scripts/project.sh 自动读取本文件。
# 全工程共用的输入与参数在 config/project.env、config/samples.tsv、config/config.yaml（统一校验）；
# project.env 写了同名项时以 project.env 为准（兼容旧工程配置）。
# 本模块读取的工程配置：（读取 03、03b、04 的结果）
# 1 = 跳过 03b 污染标记（下游 Tier1 无法确认非污染，会写警告）；默认 0。
MIRNA_SKIP_CONTAMINATION=0
