#!/bin/bash

ANNOTATION_CSV="/mnt/f/OneDrive/文档（科研）/脚本/Download/1-fasta-nucmer/2-nucmer运行/1-mtDNA/conf/mutation_annotation.csv"
INPUT_VCF="/mnt/f/0_现代DNA处理流程/output/merge/merged_filtered.noN.vcf.gz"
OUTPUT_VCF="/mnt/f/0_现代DNA处理流程/output/merge/merged_filtered.noN.anno.vcf.gz"

/home/luolintao/miniconda3/envs/pyg/bin/python3 \
    /mnt/f/OneDrive/文档（科研）/脚本/Download/1-fasta-nucmer/2-nucmer运行/1-mtDNA/script/6-3-annotate_vcf.py \
    "$ANNOTATION_CSV" "$INPUT_VCF" "$OUTPUT_VCF"

# 索引输出VCF（假设为bgzip压缩的vcf.gz）
bcftools index "$OUTPUT_VCF"
