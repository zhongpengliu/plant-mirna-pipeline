# 版本、冻结与唯一current
版本号、物理目录名、mainline.version/tree必须自洽。已有冻结正式树永不就地修改；复制源码到真实新candidate，重新配置并绑定输入SHA，测试/验收后才发布。不得移动仍被源契约引用的运行路径。
每版保留运行时candidate配置与日志作为历史；正式发布状态不伪造为作业执行时状态。正式源码manifest记录最终文件字节，源码tar SHA登记relase/VERSIONS.tsv；CURRENT.md说明真实范围与限制。通过临时符号链接+os.replace原子切唯一current。旧版仅归档，数据不删除。
本次01–11科学结果只读复用；01c前向QC、07后续影响审计、12摘要刷新有各自真实作业。source public包与private报告/验收包分开，禁止把报告数据上传公共仓库。
