#!/bin/bash

# 定义输入文件路径
input_file="/mnt/c/Users/Administrator/Desktop/merged_sequences.fasta"
output_dir="/mnt/g/0_现代DNA处理流程/input/14_AlmeidaSR2025/"

# 创建输出目录
mkdir -p "$output_dir"

# 使用单个 awk 脚本拆分 FASTA 文件
awk -v out_dir="$output_dir" '
  /^>/ {
    # 提取序列ID（假设ID是第一个空白前的部分）
    id = substr($0, 2)
    sub(/[ \t].*/, "", id)
    # 构建输出文件路径
    file = out_dir "/" id ".fasta"
    # 关闭之前的文件
    if (out) close(out)
    out = file
  }
  {
    print >> out
  }
' "$input_file"

echo "FASTA文件已拆分至: $output_dir"
