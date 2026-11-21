# 配置与输入身份
现场工程：project.env/samples.tsv/comparisons.tsv/mainline.json以及各模块config/*_inputs.json显式记录私网绝对路径、版本、输入大小/mtime/SHA和只读来源。源码中的固定工具/参考身份可复用，但数据路径不是通用默认。
公开包仅提供*.template / *.template.json，REQUIRED_*或/REQUIRED/是未配置占位符，不能原样运行。先复制到新可写candidate，再逐项填真实路径与SHA；不要移动历史来源，也不要复用complete.done假装本项目已完成。
mainline模板的status必须由人工完成配置审查后改为release_candidate，version/tree与实际目录一致；原始/参考/工具和期望谱系统一配置，不用样本名分支。entry_guard核验模块角色、冻结状态和Slurm实际资源。sbatch的绝对路径是现场配置slurm_sbatch，不硬编码在算法。
01c输入只允许原始库和预先准备的参考；posterior配置只属于07。07缺下游不当零，已配置缺文件/hash不符则失败。结果不能用污染过滤“消警告”；需要改变科学计数必须另授权新版本。
资源变更需同步模块SBATCH声明、对应MIRNA_RUN契约与输入cpus/memory_gib，并重跑资源测试；不得让project.env大默认覆盖实际小分配。运行前source模板中不应含凭据，软件环境通过pixi.lock固定。

测试锁requirements-test.lock针对本次Linux x86_64 / Python3.12验证环境。公开源码不附wheelhouse：先以匹配平台下载并按锁SHA核验至tools/review-wheels，再配置release_review.template.json为真实工具位置；Slurm标准review在候选隔离venv安装，不改共享冻结环境。其他平台需重新锁定/测试，不声称二进制跨平台复现。
