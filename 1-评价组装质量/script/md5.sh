#!/usr/bin/env bash
# 文件：batch_md5_stream.sh
# 功能：根据 ID.list 中的绝对路径批量计算 fasta（去 header/空行后）的 MD5，
#       并实时写入 ID<TAB>MD5 到 md5.txt，降低内存占用

# 1. 路径定义
ID_LIST="/mnt/d/幽门螺旋杆菌/原始序列/本次/script/ID.list.txt"
OUTPUT_DIR="/mnt/d/幽门螺旋杆菌/原始序列/本次/md"
OUTPUT_FILE="$OUTPUT_DIR/md5.txt"

# 2. 确保输出目录存在
mkdir -p "$OUTPUT_DIR"

# 3. 新建输出文件并写入表头（可选）
echo -e "ID\tMD5" > "$OUTPUT_FILE"

# 4. 按行读取绝对路径，批量计算并实时写入
while IFS= read -r FILE_PATH; do
  if [[ -f "$FILE_PATH" ]]; then
    # 提取文件名，不带目录、不带 .fasta 后缀 作为 ID
    ID=$(basename "$FILE_PATH" .fasta)
    # 直接管道计算并实时写入：去 header、删空行 → md5sum → awk 拼接 ID
    grep -v '^>' "$FILE_PATH" \
      | sed '/^$/d' \
      | md5sum \
      | awk -v id="$ID" '{ print id "\t"$1 }' \
      >> "$OUTPUT_FILE"
  else
    echo "警告：找不到文件 $FILE_PATH" >&2
  fi
done < "$ID_LIST"

echo "全部完成，MD5 列表保存在：$OUTPUT_FILE"
