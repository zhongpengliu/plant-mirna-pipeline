# 第三方软件与许可
工作流调用的miRTrace、Bowtie、samtools、strucVis、fastp、PAREsnip2、eggNOG-mapper及其依赖保留各自许可证和引用要求；环境版本见pixi.toml/pixi.lock及输入工具身份记录。源码包不内嵌这些软件二进制、参考索引或测序数据。
本项目未在本次任务擅自指定新的全局开源许可证；公开源码不等于替上游工具改变许可。新增测试依赖通过requirements-test.lock固定版本与wheel SHA，审计环境单独建立，不修改冻结环境。
