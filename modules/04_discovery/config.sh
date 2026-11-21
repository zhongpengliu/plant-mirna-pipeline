# 04 miRNA 预测（ShortStack / miRador / miRDeep-P2 / sRNAminer）：本模块参数。run.slurm 与 steps/*.sh 经 scripts/project.sh 自动读取本文件。
# 全工程共用的输入与参数在 config/project.env、config/samples.tsv、config/config.yaml（统一校验）；
# project.env 写了同名项时以 project.env 为准（兼容旧工程配置）。
# 本模块读取的工程配置：MIRNA_GENOME_FASTA、MIRNA_ORGANISM、MIRNA_THREADS、MIRNA_MEMORY_GB、MIRNA_SHARED_ROOT、samples.tsv
# miRador 扫描与候选比对的进程数；留空时为 MIRADOR_JOBS 或 min(4, MIRNA_THREADS)。
MIRADOR_EINVERTED_JOBS=
MIRADOR_ANNOTATION_JOBS=
# sRNAminer 单个 JVM 的堆上限（GB）；线程数与并行文库数在 config/config.yaml 设置。
SRNAMINER_JAVA_GB=32
