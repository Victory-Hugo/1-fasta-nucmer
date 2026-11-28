#!/usr/bin/env bash
set -euo pipefail

# ========= 路径配置 =========
BASE_DIR="/mnt/f/0_现代DNA处理流程/output/Archive"
# todo 请根据实际情况修改以下路径
IN_VCF="${BASE_DIR}/merged_clean.vcf.gz"
REF_FA="/mnt/f/OneDrive/文档（科研）/脚本/Download/1-fasta-nucmer/2-nucmer运行/1-mtDNA/conf/chrM.fasta"
BIALLELIC_VCF="${BASE_DIR}/merged_biallelic.vcf.gz"
FILTERED_VCF="${BASE_DIR}/merged_filtered.vcf.gz"
FILTERED_N_VCF="${BASE_DIR}/merged_filtered.N.vcf.gz"

echo "开始VCF过滤处理..."

# 第一步：基础VCF过滤和规范化
echo "步骤1: 删除INFO字段,规范化双等位基因变异,过滤非标准碱基"
echo "正在处理VCF文件:$IN_VCF.如果文件很大,可能需要一些时间...只要终端没有报错,就代表正在处理。"
bcftools annotate -x INFO -Ou "$IN_VCF" | \
bcftools norm -m-any -Ou | \
bcftools view -e 'REF~"[^ACGTN]" || ALT~"[^ACGTN,]"' -Ou | \
bcftools norm -c s -f "$REF_FA" -Oz -o "$BIALLELIC_VCF"

echo "步骤1完成，已保存双等位基因VCF文件: $BIALLELIC_VCF"

# 创建索引文件
echo "正在创建索引文件..."
bcftools index "$BIALLELIC_VCF"

# 第二步：过滤变异位点（保留有变异的位点，排除所有样本都是参考基因型的位点）
echo "正在过滤无变异位点..."
bcftools view -i 'GT="1/1"' -Oz -o "$FILTERED_VCF" "$BIALLELIC_VCF"

echo "步骤2完成，已保存过滤后的VCF文件: $FILTERED_VCF"

# 创建最终文件的索引
echo "正在创建最终文件索引..."
bcftools index "$FILTERED_VCF"

# 第三步：将ALT=N的位点全部删除
echo "步骤3: 删除ALT=N的位点..."
bcftools view -e 'ALT="N"' -Oz -o "$FILTERED_N_VCF" "$FILTERED_VCF"
echo "步骤3完成，已保存过滤ALT=N的VCF文件: $FILTERED_N_VCF"
# 创建索引文件
echo "正在创建ALT=N过滤后的VCF文件索引..."
bcftools index "$FILTERED_N_VCF"


echo "VCF过滤处理完成！"
echo "双等位基因VCF文件: $BIALLELIC_VCF"
echo "最终过滤VCF文件: $FILTERED_VCF"
echo "ALT=N过滤后的VCF文件: $FILTERED_N_VCF"

