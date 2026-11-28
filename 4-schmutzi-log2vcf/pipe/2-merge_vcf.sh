#!/usr/bin/env bash
# 步骤 2：把步骤 1 产出的单样本 VCF 分层合并为一个多样本 VCF
# 待合并样本只从 log/success.log 第一列派生，不扫描 VCF 目录
set -euo pipefail

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
PROJECT_ROOT=$(cd "$SCRIPT_DIR/.." && pwd)
CONFIG_PATH="$PROJECT_ROOT/conf/2-merge_vcf.yaml"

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

require_var CFG_PROJECT_INPUT_TABLE
require_var CFG_PATHS_INPUT_VCF_DIR
require_var CFG_PATHS_OUTPUT_RESULT
require_var CFG_PATHS_TEMP
require_var CFG_TOOLS_PYTHON_BIN
require_var CFG_TOOLS_BCFTOOLS_BIN
require_var CFG_RUNTIME_JOBS
require_var CFG_MERGE_BATCH_SIZE
require_var CFG_MERGE_MISSING_TO_REF
require_var CFG_MERGE_OUTPUT_NAME

SUCCESS_LOG=$(resolve_path "$CFG_PROJECT_INPUT_TABLE")
VCF_DIR=$(resolve_path "$CFG_PATHS_INPUT_VCF_DIR")
OUTPUT_RESULT=$(resolve_path "$CFG_PATHS_OUTPUT_RESULT")
TEMP_DIR=$(resolve_path "$CFG_PATHS_TEMP")
PYTHON_BIN=$(resolve_path "$CFG_TOOLS_PYTHON_BIN")
BCFTOOLS_BIN=$(resolve_path "$CFG_TOOLS_BCFTOOLS_BIN")

if [[ ! -f "$SUCCESS_LOG" ]]; then
    echo "[ERROR] 步骤 1 的成功日志不存在，请先运行 pipe/1-log2vcf.sh: $SUCCESS_LOG" >&2
    exit 1
fi

mkdir -p "$OUTPUT_RESULT" "$TEMP_DIR"

# ---- 由 success.log 的样本名推导单样本 VCF 路径清单 ----
VCF_LIST="$TEMP_DIR/vcf_list.txt"
: > "$VCF_LIST"
sample_count=0
while IFS=$'\t' read -r sample_id _; do
    [[ -n "$sample_id" ]] || continue
    printf '%s/%s.vcf.gz\n' "$VCF_DIR" "$sample_id" >> "$VCF_LIST"
    sample_count=$((sample_count + 1))
done < "$SUCCESS_LOG"

if [[ "$sample_count" -eq 0 ]]; then
    echo "[ERROR] success.log 中没有任何成功样本" >&2
    exit 1
fi
echo "[INFO] 从 success.log 读取到 $sample_count 个待合并样本"

MERGED_VCF="$OUTPUT_RESULT/$CFG_MERGE_OUTPUT_NAME"
STATS_TSV="$OUTPUT_RESULT/2-1-merge_stats.tsv"

"$PYTHON_BIN" "$PROJECT_ROOT/python/2-1-merge_vcf.py" \
    --vcf-list       "$VCF_LIST" \
    --output-vcf     "$MERGED_VCF" \
    --stats-tsv      "$STATS_TSV" \
    --temp-dir       "$TEMP_DIR" \
    --bcftools-bin   "$BCFTOOLS_BIN" \
    --threads        "$CFG_RUNTIME_JOBS" \
    --batch-size     "$CFG_MERGE_BATCH_SIZE" \
    --missing-to-ref "$CFG_MERGE_MISSING_TO_REF"

echo "[INFO] 合并产物: $MERGED_VCF"
echo "[INFO] 合并统计: $STATS_TSV"
echo "[OK] 2-merge_vcf finished."
