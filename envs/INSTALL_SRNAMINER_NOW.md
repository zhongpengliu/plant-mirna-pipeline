# 当前服务器只安装 sRNAminer

目的：只新增 `mirna-srnaminer`，保留所有已经安装的环境。
需要服务器能访问 conda-forge 和 Bioconda；不需要先上传整个工程，不需要激活环境。

## 直接复制执行

```bash
# 只在不存在时创建；已存在则不更新、不删除。
if micromamba env list | awk '$1=="mirna-srnaminer" {found=1} END {exit !found}'; then
  echo "mirna-srnaminer 已存在，跳过安装。"
else
  micromamba create -y -n mirna-srnaminer \
    --override-channels -c conda-forge -c bioconda \
    python=3.10 srnaminer=1.1.2
fi

# 核验入口能启动；这不是预测命令。
micromamba run -n mirna-srnaminer sRNAminer -h
micromamba run -n mirna-srnaminer sRNAminer miRNA_identification -h
```

若安装报错或返回非零退出码，不要继续预测；保留安装输出。
完整依赖核验与冻结版本，在上传新版 setup.sh 后只运行：

```bash
bash $PROJECT_ROOT/scripts/verify_envs.sh mirna-srnaminer
```

依赖由 [Bioconda 配方](https://github.com/bioconda/bioconda-recipes/blob/master/recipes/srnaminer/meta.yaml) 自动安装到新环境。
不重装 miRScore，也不重新创建其他旧环境；不改变前体序列、九份 clean FASTQ 或现有 154 条代表结果。
入口命令区分大小写：软件包名是 `srnaminer`，运行命令是 `sRNAminer`。
