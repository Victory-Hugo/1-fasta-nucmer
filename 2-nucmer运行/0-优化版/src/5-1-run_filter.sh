#!/usr/bin/env bash
# Step 5：N 值过滤——把 ALT 中的 N 换成缺失基因型（./.），不删除位点行。
#
# 用法: bash 5-1-run_filter.sh <输入.vcf[.gz]> <输出.vcf.gz> [线程数] [absent_sites] [drop_all_missing]
#   absent_sites     : none|ref|unknown，写入输出头部的语义声明，默认 ref
#   drop_all_missing : true|false，是否丢弃全样本均缺失的位点，默认 false

set -euo pipefail

if [ "$#" -lt 2 ]; then
    echo "用法: $0 <输入.vcf[.gz]> <输出.vcf.gz> [线程数] [absent_sites] [drop_all_missing]" >&2
    echo "示例: $0 merged.vcf.gz merged_clean.vcf.gz 8 ref false" >&2
    exit 1
fi

INPUT_FILE="$1"
OUTPUT_FILE="$2"
THREADS="${3:-$(nproc)}"
# 默认 ref：本流程未写出的位点代表有覆盖且等于参考，在头部把这条约定写清楚
ABSENT_SITES="${4:-ref}"
DROP_ALL_MISSING="${5:-false}"

if [ ! -f "$INPUT_FILE" ]; then
    echo "错误: 输入文件不存在: $INPUT_FILE" >&2
    exit 1
fi

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
FILTER_EXEC="$SCRIPT_DIR/5-1-filter_n_alts"

# 过滤器随流程一起自编译，不依赖任何预编译的二进制
bash "$SCRIPT_DIR/5-1-build.sh" "${CXX_BIN:-g++}"

if [ ! -x "$FILTER_EXEC" ]; then
    echo "错误: 过滤器不可执行: $FILTER_EXEC" >&2
    exit 1
fi

FILTER_ARGS=(--threads "$THREADS" --absent-sites "$ABSENT_SITES")
if [ "$DROP_ALL_MISSING" = "true" ]; then
    FILTER_ARGS+=(--drop-all-missing)
fi

OUTPUT_DIR="$(dirname "$OUTPUT_FILE")"
mkdir -p "$OUTPUT_DIR"

echo "开始处理文件: $INPUT_FILE"
echo "输出文件: $OUTPUT_FILE"
echo "使用线程数: $THREADS"
echo "absent_sites 声明: $ABSENT_SITES"
echo "丢弃全缺失位点: $DROP_ALL_MISSING"

# 全程管道，不落中间明文文件
if [[ "$INPUT_FILE" == *.gz ]]; then
    zcat "$INPUT_FILE" | "$FILTER_EXEC" "${FILTER_ARGS[@]}" | bgzip -@ "$THREADS" > "$OUTPUT_FILE"
else
    "$FILTER_EXEC" "${FILTER_ARGS[@]}" < "$INPUT_FILE" | bgzip -@ "$THREADS" > "$OUTPUT_FILE"
fi

echo "生成索引文件..."
if ! tabix -p vcf -f "$OUTPUT_FILE"; then
    echo "警告: 索引生成失败，但主要处理已完成" >&2
fi

echo "处理完成!"
echo "输出文件: $OUTPUT_FILE"

if command -v bcftools &> /dev/null; then
    echo "文件统计:"
    bcftools stats "$OUTPUT_FILE" | grep "^SN" | head -10
fi
