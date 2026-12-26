#!/usr/bin/env bash
# 在 09 里用 Pixi 的 mirna-psrobot 环境运行，参数为作者的 v1.2 源码包。
# 保留原有 C 内存边界修复，配对规则不变。生成 psrobot/psRobot_tar。
set -euo pipefail
archive=$1
# 旧版补丁只适用这一份作者源码。
printf 'e8f0aa76b4b4addb03449a66a71d531327d4edf36ca8e623c006cf66beae7102  %s\n' "$archive" | sha256sum -c -
mkdir psrobot
tar -xzf "$archive" -C psrobot --strip-components=1
cd psrobot
patch -p1 < ../psrobot_tar_bounds_v1.patch
make -B cc=x86_64-conda-linux-gnu-gcc CFLAGS='-std=gnu89 -include ctype.h -fopenmp' _psRobot_tar
test -x psRobot_tar
