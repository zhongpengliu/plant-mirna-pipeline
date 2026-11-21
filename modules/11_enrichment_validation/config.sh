# 11 富集分析：本模块参数。run.slurm 与 steps/*.sh 经 scripts/project.sh 自动读取本文件。
# 全工程共用的输入与参数在 config/project.env、config/samples.tsv、config/config.yaml（统一校验）；
# project.env 写了同名项时以 project.env 为准（兼容旧工程配置）。
# 上游 09 路径、路线、比较与哈希在 config/current_inputs.env（可用 MIRNA_11_* 环境变量覆盖）。
# 本模块读取的工程配置：MIRNA_TERM2GENE（可选；未提供时只导出基因列表）。
# 运行配额在 config/run_resources.env，须与 run.slurm 的 #SBATCH 一致。
