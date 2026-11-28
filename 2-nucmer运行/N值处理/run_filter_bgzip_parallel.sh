#!/bin/bash
# run_filter_bgzip_parallel.sh
# 与 run_filter.sh 功能相同，但用 bgzip -d 多线程解压替换 zcat（单线程）
set -euo pipefail

INPUT_FILE="$1"
OUTPUT_FILE="$2"
THREADS="${3:-$(nproc)}"

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
FILTER_EXEC="$SCRIPT_DIR/N值处理"

BGZIP="/home/luolintao/miniconda3/envs/BigLin/bin/bgzip"
TABIX="/home/luolintao/miniconda3/envs/BigLin/bin/tabix"

[[ -f "$INPUT_FILE" ]]  || { echo "错误: 输入文件不存在: $INPUT_FILE" >&2; exit 1; }
[[ -f "$FILTER_EXEC" ]] || { echo "错误: 可执行文件不存在: $FILTER_EXEC" >&2; exit 1; }
[[ -x "$FILTER_EXEC" ]] || { echo "错误: 文件没有执行权限: $FILTER_EXEC" >&2; exit 1; }

mkdir -p "$(dirname "$OUTPUT_FILE")"

echo "[$(date '+%Y-%m-%d %H:%M:%S')] 开始处理: $INPUT_FILE"
echo "[$(date '+%Y-%m-%d %H:%M:%S')] 输出文件: $OUTPUT_FILE"
echo "[$(date '+%Y-%m-%d %H:%M:%S')] 线程数  : $THREADS"

"$BGZIP" -d -@ "$THREADS" -c "$INPUT_FILE" \
    | "$FILTER_EXEC" --threads "$THREADS" \
    | "$BGZIP" -@ "$THREADS" > "$OUTPUT_FILE"

echo "[$(date '+%Y-%m-%d %H:%M:%S')] 压缩完成，正在建索引..."
"$TABIX" -p vcf "$OUTPUT_FILE"

echo "[$(date '+%Y-%m-%d %H:%M:%S')] 全部完成: $OUTPUT_FILE"
