# 预测器与参考数据

以下源码按固定提交原样保留。两个工具均在本项目的 Pixi Python 运行，未启用剪切功能。

- [DNApi 1.1](https://github.com/jnktsj/DNApi/tree/2727bf4e5d2f6bdf445ce4892cf10fc405eeb469/dnapilib) 的 dnapilib Python 模块和 MIT 许可。调用 iterative_adapter_prediction，k 为 9、11，ratio 为 1.2、1.3、1.4。把 A 集实际记录数传给 sample_num。
- [FindAdapt](https://github.com/chc-code/findadapt/blob/47bf1f125fd636314443a65cf2902aef3110b7d9/findadapt) 原始 Python 程序和 GPLv3 许可。采用内置的 Aho–Corasick 实现，指定 other 及自定义参考。文件本身仅含 A 集，停止条件设为 A 记录数加一。上游按整块估算处理量，日志中的读数不能代替 sampling.tsv。输出 total_reads 的含义是参考匹配记录数。
- [植物参考来源](https://github.com/chc-code/findadapt/tree/47bf1f125fd636314443a65cf2902aef3110b7d9/data) 为 FindAdapt 的 ath、osa、zma、bdi、sbi、gma、vvi、stu、sly 九个 .refseq.pkl 文件。取键中长 18–26 nt 的 ACGT 序列，保留在至少两个物种完全相同者，去重排序得到 153 条。FASTA 标题标注来源。运行时仅读取纯文本 FASTA，不加载外部 pickle。面板用于判断两端间隔，不限定原始 reads 长度，不作物种注释。
- [nf-core/smrnaseq 3.0.0](https://github.com/nf-core/smrnaseq/blob/3.0.0/assets/known_adapters.fa) 的公开接头表和 MIT 许可。B 在确定唯一切点后查表，锁定完整匹配的序列。C 只验证该方案并标注相容名称。多个试剂盒可有相同的固定序列。

替换参考时在 `library_profile.toml` 的 `mature_panel` 指定新的成熟序列 FASTA。每条 DNA 序列写在一行。参考较少或物种距离较远时，保守 miRNA 匹配数可能不足。
