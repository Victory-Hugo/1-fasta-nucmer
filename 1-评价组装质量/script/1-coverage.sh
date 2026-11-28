#!/usr/bin/env bash
set -euo pipefail

# 常量定义
REF="/mnt/f/OneDrive/文档（科研）/脚本/Download/1-fasta-nucmer/1-评价组装质量/conf/NC_000915.fasta"
LIST="/mnt/f/OneDrive/文档（科研）/脚本/Download/1-fasta-nucmer/1-评价组装质量/conf/ID.list.txt"
OUTPUT_DIR="/mnt/d/幽门螺旋杆菌/原始序列/本次/temp/conerage"

mkdir -p "${OUTPUT_DIR}"

# 处理每个样本的函数
process_sample() {
  QUERY="$1"
  # 去掉路径和后缀，作为样本名
  BASENAME=$(basename "${QUERY}" .fasta)
  TMPDIR=$(mktemp -d)

  # 1. 复制参考并索引
  TMP_REF="${TMPDIR}/ref.fasta"
  cp "${REF}" "${TMP_REF}"
  bwa index -p "${TMPDIR}/ref_idx" "${TMP_REF}"
  samtools faidx "${TMP_REF}"

  # 2. 比对、过滤、排序
  bwa mem -t 8 "${TMPDIR}/ref_idx" "${QUERY}" \
    | samtools view -b -q 30 -F 4 - \
    | samtools sort -o "${TMPDIR}/${BASENAME}.sorted.bam"

  # 3. 建索引
  samtools index "${TMPDIR}/${BASENAME}.sorted.bam"

  # 4. 提取 BED、合并区间
  bedtools bamtobed -i "${TMPDIR}/${BASENAME}.sorted.bam" \
    | bedtools sort -i - \
    | bedtools merge -i - > "${TMPDIR}/${BASENAME}.merged.bed"

  # 5. 计算覆盖总长度 L_covered
  covered_len=$(awk 'BEGIN{s=0}{s+=$3-$2}END{print s}' \
    "${TMPDIR}/${BASENAME}.merged.bed")

  # 6. 计算参考序列总长度 L_ref
  ref_len=$(cut -f2 "${TMP_REF}.fai" | paste -sd+ - | bc)

  # 7. 计算覆盖度
  coverage=$(awk -v cl="${covered_len}" -v rl="${ref_len}" \
    'BEGIN{printf "%.2f%%", cl/rl*100}')

  # 8. 输出到 CSV
  OUTFILE="${OUTPUT_DIR}/${BASENAME}_coverage.csv"
  echo "sample,covered_length,ref_length,coverage" > "${OUTFILE}"
  echo "${BASENAME},${covered_len},${ref_len},${coverage}" >> "${OUTFILE}"

  # 清理
  rm -rf "${TMPDIR}"
}

export -f process_sample
export REF OUTPUT_DIR

# 并行执行（CPU 核心数自动探测；如需限制可加 -j 4 等）
parallel process_sample {} :::: "${LIST}"
