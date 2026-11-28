#!/bin/bash

# N值处理 - VCF文件过滤脚本
# 用法: bash run_filter.sh <输入.vcf[.gz]> <输出.vcf.gz> [线程数]

set -euo pipefail

# 参数检查
if [ "$#" -lt 2 ]; then
    echo "用法: $0 <输入.vcf[.gz]> <输出.vcf.gz> [线程数]" >&2
    echo "示例: $0 input.vcf.gz output.vcf.gz 8" >&2
    exit 1
fi

INPUT_FILE="$1"
OUTPUT_FILE="$2"
THREADS="${3:-$(nproc)}"

# 检查输入文件是否存在
if [ ! -f "$INPUT_FILE" ]; then
    echo "错误: 输入文件不存在: $INPUT_FILE" >&2
    exit 1
fi

# 获取脚本所在目录
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
FILTER_EXEC="$SCRIPT_DIR/N值处理"

# 检查可执行文件是否存在
if [ ! -f "$FILTER_EXEC" ]; then
    echo "错误: 可执行文件不存在: $FILTER_EXEC" >&2
    exit 1
fi

if [ ! -x "$FILTER_EXEC" ]; then
    echo "错误: 文件没有执行权限: $FILTER_EXEC" >&2
    exit 1
fi

# 创建输出目录
OUTPUT_DIR="$(dirname "$OUTPUT_FILE")"
mkdir -p "$OUTPUT_DIR"

echo "开始处理文件: $INPUT_FILE"
echo "输出文件: $OUTPUT_FILE"
echo "使用线程数: $THREADS"

# 直接通过管道处理，根据输入文件类型选择读取方式
echo "处理并压缩输出..."
if [[ "$INPUT_FILE" == *.gz ]]; then
    # 输入是压缩文件：zcat -> 过滤 -> bgzip
    zcat "$INPUT_FILE" | "$FILTER_EXEC" --threads "$THREADS" | bgzip -@ "$THREADS" > "$OUTPUT_FILE"
else
    # 输入是未压缩文件：直接过滤 -> bgzip
    "$FILTER_EXEC" --threads "$THREADS" < "$INPUT_FILE" | bgzip -@ "$THREADS" > "$OUTPUT_FILE"
fi

if [ $? -ne 0 ]; then
    echo "错误: 处理过程失败" >&2
    exit 1
fi

# 生成索引
echo "生成索引文件..."
tabix -p vcf "$OUTPUT_FILE"

if [ $? -ne 0 ]; then
    echo "警告: 索引生成失败，但主要处理已完成" >&2
fi

echo "处理完成!"
echo "输出文件: $OUTPUT_FILE"
echo "索引文件: ${OUTPUT_FILE}.tbi"

# 显示统计信息
if command -v bcftools &> /dev/null; then
    echo "文件统计:"
    bcftools stats "$OUTPUT_FILE" | grep "^SN" | head -10
fi