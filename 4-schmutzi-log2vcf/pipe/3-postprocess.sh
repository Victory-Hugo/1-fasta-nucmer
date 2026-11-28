#!/usr/bin/env bash
# 步骤 3：合并结果的后处理（可选 N 等位基因清理、重算 AC/AN）与缺失率质控统计
set -euo pipefail

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
PROJECT_ROOT=$(cd "$SCRIPT_DIR/.." && pwd)
CONFIG_PATH="$PROJECT_ROOT/conf/3-postprocess.yaml"

if [[ ! -f "$CONFIG_PATH" ]]; then
    echo "[ERROR] Config file not found: $CONFIG_PATH" >&2
    exit 1
fi

source "$PROJECT_ROOT/script/load_config.sh" "$CONFIG_PATH"
bash "$PROJECT_ROOT/script/check_env.sh" "$CONFIG_PATH"

require_var() {
    local var_name="$1"
    if [[ -z "${!var_name:-}" ]]; then
        echo "[ERROR] Missing required config value: $var_name" >&2
        exit 1
    fi
}

resolve_path() {
    local raw_path="$1"
    if [[ "$raw_path" = /* ]]; then
        printf '%s\n' "$raw_path"
    else
        printf '%s\n' "$PROJECT_ROOT/$raw_path"
    fi
}

require_var CFG_PROJECT_INPUT_VCF
require_var CFG_PATHS_OUTPUT_RESULT
require_var CFG_PATHS_TEMP
require_var CFG_TOOLS_PYTHON_BIN
require_var CFG_TOOLS_BCFTOOLS_BIN
require_var CFG_TOOLS_BGZIP_BIN
require_var CFG_RUNTIME_JOBS
require_var CFG_POSTPROCESS_DROP_N_ALLELES
require_var CFG_POSTPROCESS_FILL_TAGS
require_var CFG_POSTPROCESS_OUTPUT_NAME

# 下面两项是后加的，缺省时按「保留全部位点、不写声明」处理，兼容旧配置文件
DROP_ALL_MISSING="${CFG_POSTPROCESS_DROP_ALL_MISSING:-false}"
ABSENT_SITES="${CFG_POSTPROCESS_ABSENT_SITES:-none}"

INPUT_VCF=$(resolve_path "$CFG_PROJECT_INPUT_VCF")
OUTPUT_RESULT=$(resolve_path "$CFG_PATHS_OUTPUT_RESULT")
TEMP_DIR=$(resolve_path "$CFG_PATHS_TEMP")
PYTHON_BIN=$(resolve_path "$CFG_TOOLS_PYTHON_BIN")
BCFTOOLS_BIN=$(resolve_path "$CFG_TOOLS_BCFTOOLS_BIN")
BGZIP_BIN=$(resolve_path "$CFG_TOOLS_BGZIP_BIN")

if [[ ! -f "$INPUT_VCF" ]]; then
    echo "[ERROR] 步骤 2 的合并结果不存在，请先运行 pipe/2-merge_vcf.sh: $INPUT_VCF" >&2
    exit 1
fi

mkdir -p "$OUTPUT_RESULT" "$TEMP_DIR"

# ---- 仅在需要清理 N 等位基因时才构建 C++ 过滤器 ----
FILTER_N_BIN=""
if [[ "$CFG_POSTPROCESS_DROP_N_ALLELES" == "true" ]]; then
    FILTER_N_BIN="$PROJECT_ROOT/src/3-1-filter_n_alts"
    bash "$PROJECT_ROOT/src/build.sh" "${CFG_TOOLS_CXX_BIN:-g++}"
fi

OUTPUT_VCF="$OUTPUT_RESULT/$CFG_POSTPROCESS_OUTPUT_NAME"
STATS_TSV="$OUTPUT_RESULT/3-1-sample_missing_stats.tsv"

"$PYTHON_BIN" "$PROJECT_ROOT/python/3-1-postprocess_vcf.py" \
    --input-vcf      "$INPUT_VCF" \
    --output-vcf     "$OUTPUT_VCF" \
    --stats-tsv      "$STATS_TSV" \
    --temp-dir       "$TEMP_DIR" \
    --bcftools-bin   "$BCFTOOLS_BIN" \
    --bgzip-bin      "$BGZIP_BIN" \
    --filter-n-bin   "$FILTER_N_BIN" \
    --drop-n-alleles "$CFG_POSTPROCESS_DROP_N_ALLELES" \
    --fill-tags      "$CFG_POSTPROCESS_FILL_TAGS" \
    --drop-all-missing "$DROP_ALL_MISSING" \
    --absent-sites   "$ABSENT_SITES" \
    --threads        "$CFG_RUNTIME_JOBS"

echo "[INFO] 后处理产物: $OUTPUT_VCF"
echo "[INFO] 缺失率统计: $STATS_TSV"
echo "[OK] 3-postprocess finished."
