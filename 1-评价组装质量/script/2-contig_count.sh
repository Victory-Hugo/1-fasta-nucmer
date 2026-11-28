#!/usr/bin/env bash
set -euo pipefail

# 输入和输出路径
input_dir="/mnt/d/幽门螺旋杆菌/原始序列/华西/成都27/"
output_file="/mnt/d/幽门螺旋杆菌/原始序列/本次/temp/contig.csv"

# 确保输出目录存在
mkdir -p "$(dirname "$output_file")"

# 写入 CSV 表头（可选）
echo "filename,contig_count" > "$output_file"

# 查找所有 fasta 文件，统计 contig 并追加到 CSV
find "$input_dir" -type f \( -iname "*.fa" -o -iname "*.fasta" -o -iname "*.fna" \) -print0 \
  | while IFS= read -r -d '' file; do
      filename=$(basename "$file")
      # 统计以 '>' 开头的行数
      count=$(grep -c '^>' "$file")
      # 输出 CSV 行：文件名,数量
      echo "$filename,$count" >> "$output_file"
    done

echo "Done. Results written to $output_file"
