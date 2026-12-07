#!/usr/bin/env bash

set -euo pipefail
IFS=$'\n\t'

# -----------------------------------------------------------------------------
# 脚本功能说明：
# 1. 对 VCF 文件进行质量过滤，包括等位基因频率和缺失率过滤
# 2. 用 bcftools stats 统计原始和过滤后文件的统计信息
# 适用场景：群体遗传学分析前的 SNP 数据预处理，保证数据质量
# -----------------------------------------------------------------------------


# 1. 定义路径（写死的变量）
BASE_DIR="/data_raid/7_luolintao/1_Baoman/4-Sequence-flow/Archive"
INPUT_VCF="${BASE_DIR}/merged_clean.SNP.vcf.gz"
OUTPUT_VCF="${BASE_DIR}/merged_clean.SNP.maf01.mms99.WGS.vcf.gz"
STATS_ORIGINAL="${BASE_DIR}/merged_clean.SNP.stats.txt"
STATS_FILTERED="${BASE_DIR}/merged_clean.SNP.maf01.mms99.WGS.stats.txt"

# 定义颜色输出
RED='\033[0;31m'
GREEN='\033[0;32m'
YELLOW='\033[1;33m'
NC='\033[0m'

# 日志函数
log_info() {
    echo -e "${GREEN}[INFO]${NC} $(date '+%Y-%m-%d %H:%M:%S') - $1"
}

log_error() {
    echo -e "${RED}[ERROR]${NC} $(date '+%Y-%m-%d %H:%M:%S') - $1" >&2
}

# 检查 bcftools 是否可用
if ! command -v bcftools &> /dev/null; then
    log_error "bcftools 未找到，请先安装"
    exit 1
fi

# 2. 检查输入文件
if [[ ! -f "${INPUT_VCF}" ]]; then
    log_error "输入文件不存在: ${INPUT_VCF}"
    exit 1
fi

log_info "开始 VCF 文件质量过滤..."
log_info "输入文件: ${INPUT_VCF}"
log_info "输出文件: ${OUTPUT_VCF}"


# 4. 执行过滤：MAF ≥ 0.01, 缺失率 ≤ 1%
log_info "执行过滤 (MAF ≥ 0.01, 缺失率 ≤ 1%)..."
bcftools view "${INPUT_VCF}" \
    --min-af 0.01 \
    -i 'F_MISSING<0.01' \
    -O z \
    --threads 32 \
    -o "${OUTPUT_VCF}"

# 5. 创建索引
log_info "创建索引文件..."
bcftools index "${OUTPUT_VCF}"

# 6. 统计
log_info "统计原始文件..."
bcftools stats "${INPUT_VCF}" > "${STATS_ORIGINAL}"
log_info "统计过滤后文件..."
bcftools stats "${OUTPUT_VCF}" > "${STATS_FILTERED}"

# 7. 输出统计摘要
log_info "过滤完成！统计摘要："
echo "----------------------------------------"
echo "原始 SNP 数量: $(grep -E '^SN.*number of SNPs:' "${STATS_ORIGINAL}" | cut -f4)"
echo "过滤后 SNP 数量: $(grep -E '^SN.*number of SNPs:' "${STATS_FILTERED}" | cut -f4)"
echo "----------------------------------------"

log_info "输出文件："
log_info "  - 过滤后 VCF: ${OUTPUT_VCF}"
log_info "  - 索引文件: ${OUTPUT_VCF}.csi"
log_info "  - 原始统计: ${STATS_ORIGINAL}"
log_info "  - 过滤统计: ${STATS_FILTERED}"


python3 /home/luolintao/test_mail.py "任务完成通知" "<p>分析已完成，请查看结果目录。</p>"
