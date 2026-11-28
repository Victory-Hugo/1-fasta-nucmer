#!/bin/bash

INPUT_FILE="/mnt/d/5-NCBI-Reference/4-MTB/序列处理流/Archive/merged_clean.vcf.gz"
OUTPUTDIR="/mnt/d/5-NCBI-Reference/4-MTB/序列处理流/Archive/"
OUTSNP="${OUTPUTDIR}/merged_clean_SNP.vcf.gz"



# 1. 提取 SNP 并压缩输出
bcftools view -v snps \
  -Oz \
  -o \
  ${OUTSNP} \
  ${INPUT_FILE}

# 2. 为生成的 VCF 建立索引（可选，但后续快速查询时推荐）
bcftools index \
  ${OUTSNP}
# 3. 发送邮件通知任务完成
python3 /home/luolintao/test_mail.py "3-core_SNP.sh/0-0-extractSNP.sh完成通知" "<p>3-core_SNP.sh/0-0-extractSNP.sh分析已完成，请查看结果目录。</p>"
