#!/bin/bash

# 输入VCF文件路径
INPUT_VCF="/mnt/c/Users/Administrator/Desktop/merged_biallelic_7544.NoN.SNP.vcf.gz"

# 输出VCF文件路径
OUTPUT_VCF="/mnt/c/Users/Administrator/Desktop/merged_biallelic_7544.NoN.SNP_fillN.vcf.gz"

# 检查输入文件是否存在
if [ ! -f "$INPUT_VCF" ]; then
    echo "错误：输入文件不存在：$INPUT_VCF"
    exit 1
fi

echo "开始处理VCF文件，将 ./. 替换为 0/0..."
echo "输入文件：$INPUT_VCF"
echo "输出文件：$OUTPUT_VCF"

# 处理VCF文件：保留头部信息，然后将数据行中的 ./. 替换为 0/0
(
  bcftools view -h "$INPUT_VCF"
  bcftools view -H "$INPUT_VCF" | \
    perl -F'\t' -lane '
      # 只有 ALT 不等于 "N" 的行才处理
      if($F[4] ne "N"){
        # 遍历所有样本列（第10列开始，索引9～$#F）
        for my $j (9 .. $#F){
          my @cols = split(/:/, $F[$j]);
          # 如果第一个字段（GT）是 ./.，就改为 0/0
          $cols[0] = "0/0" if $cols[0] eq "./.";
          $F[$j] = join(":", @cols);
        }
      }
      print join("\t", @F);
    '
) | bgzip -c > "$OUTPUT_VCF"

# 创建索引文件
echo "创建索引文件..."
tabix -p vcf "$OUTPUT_VCF"

echo "处理完成！"
echo "输出文件：$OUTPUT_VCF"