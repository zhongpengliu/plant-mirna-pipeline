# 当前模块接口
唯一用户入口：workflow.sh；计划/顺序与来源见README.md、config/mainline.json。标准计算入口modules/<name>/run.slurm，统一entry_guard先做身份/冻结/授权/Slurm资源检查，单独计算只在新candidate。
01c只做前向QC；07消费早期证据做可选后验审计，无反向调用；12只读消费。无新增污染过滤、不猜UMI/5′剪切。不使用退役run_pipeline。版本/输入哈希不符、缺已配置输入、重复身份、未知变换均fail-closed，缺可选07为PENDING而非0。
历史数据角色是accepted_readonly，不能通过普通提交绕过只读门禁。新工程需重新配置/固定输入并测试，不能把现场路径当成通用可运行默认。
