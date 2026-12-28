#!/usr/bin/env bash
# 09b sRNAminer 专用。使用现有 Pixi 编译环境和锁定的 Bioconda 同源包。
# 只给 FASTA 36.3.8g 原有随机初始化函数传入固定种子，保留统计抽样和打分。
set -euo pipefail
archive=$1
printf 'fa5318b6f8d6a3cfdef0d29de530eb005bfd3ca05835faa6ad63663f8dce7b2e  %s\n' "$archive" | sha256sum -c -
mkdir fasta36
tar -xzf "$archive" -C fasta36 --strip-components=1
cd fasta36
patch -s -F 0 --forward -p1 < ../fasta36_seed.patch
make -C src -f ../make/Makefile.linux64_sse2 fasta36 \
    CC="x86_64-conda-linux-gnu-gcc -O2 -msse2" LIB_M=-lm
test -x bin/fasta36
# 在 09/fasta36/bin 下检查新程序。原环境中的 fasta36 和 ssearch36 不变。
bin/fasta36 -h </dev/null 2>&1 | grep -F '36.3.8g'
