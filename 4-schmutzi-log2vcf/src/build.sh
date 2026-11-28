#!/usr/bin/env bash
# 编译 src/3-1-filter_n_alts.cpp
# 仅在 conf/3-postprocess.yaml 的 drop_n_alleles 为 true 时才需要
# 参数：$1 = C++ 编译器（默认 g++）
set -euo pipefail

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
CXX_BIN="${1:-g++}"
SOURCE_FILE="$SCRIPT_DIR/3-1-filter_n_alts.cpp"
TARGET_BIN="$SCRIPT_DIR/3-1-filter_n_alts"

if ! command -v "$CXX_BIN" >/dev/null 2>&1; then
    echo "[ERROR] C++ 编译器不可用: $CXX_BIN" >&2
    exit 1
fi

if [[ ! -f "$SOURCE_FILE" ]]; then
    echo "[ERROR] 源文件不存在: $SOURCE_FILE" >&2
    exit 1
fi

# 源文件比二进制新时才重新编译，避免每次运行都重复构建
if [[ -x "$TARGET_BIN" && "$TARGET_BIN" -nt "$SOURCE_FILE" ]]; then
    echo "[INFO] 二进制已是最新，跳过编译: $TARGET_BIN"
    exit 0
fi

echo "[INFO] 编译 $SOURCE_FILE"
"$CXX_BIN" -std=c++17 -O3 -pthread "$SOURCE_FILE" -o "$TARGET_BIN"
echo "[OK] 编译完成: $TARGET_BIN"
