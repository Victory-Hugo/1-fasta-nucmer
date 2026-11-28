#!/bin/bash
#todo不同的文献有不同的位点需要去除，这里给出一个示例脚本，去除一些常见的热点位点。
#todo更精细的去处位点请使用./2-nucmer运行/1-mtDNA/script/6-2-VCF-hots.py
set -euo pipefail

# 并行线程数
THREADS=32

# 基础目录
BASE="/mnt/f/0_现代DNA处理流程/output/merge/"

# 输入文件
INPUT="$BASE/merged_biallelic.vcf.gz"

# 仍然可选地生成一个仅含 SNP 的文件
NOINDEL="$BASE/merged_biallelic.SNP.vcf.gz"

# 下游各类派生文件 —— 统统直接基于 $INPUT
OUT_COMPLETE="$BASE/Complete_sequence.vcf.gz"
OUT_HOTS="$BASE/merged_filtered.noN.anno.SNP_去除hots.vcf.gz"

########################################
echo "[0] （可选）提取所有 SNP（去除 InDel）"
bcftools view \
  --threads $THREADS \
  -r chrM \
  -v snps \
  -Oz -o "$NOINDEL" \
  "$INPUT"
bcftools index --threads $THREADS "$NOINDEL"


# -------- [1] 去除指定热点位点（表达式版） --------
bcftools view --threads $THREADS \
  -e 'POS==308 || POS==309 || POS==310 || POS==314 || POS==315 || (POS>=515 && POS<=522) || POS==16182 || POS==16183 || (POS>=16192 && POS<=16194) || POS==16519' \
  -Oz -o "$OUT_HOTS" \
  "$INPUT"


# 索引所有生成的 VCF
for f in "$OUT_COMPLETE"  "$OUT_HOTS" ; do
  bcftools index --threads $THREADS -f "$f"
done

echo "全部处理完成。"
