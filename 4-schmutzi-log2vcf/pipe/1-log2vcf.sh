#!/usr/bin/env bash
# 步骤 1：把 input/path.txt 中列出的 schmutzi 日志逐个转换为单样本 VCF
# 断点续跑完全依赖 log/success.log，不扫描任何输出目录
set -euo pipefail

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
PROJECT_ROOT=$(cd "$SCRIPT_DIR/.." && pwd)
CONFIG_PATH="$PROJECT_ROOT/conf/1-log2vcf.yaml"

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
require_var CFG_PATHS_OUTPUT_RESULT
require_var CFG_PATHS_TEMP
require_var CFG_TOOLS_PYTHON_BIN
require_var CFG_TOOLS_BGZIP_BIN
require_var CFG_TOOLS_TABIX_BIN
require_var CFG_RUNTIME_JOBS
require_var CFG_CALLING_MIN_QUAL
require_var CFG_CALLING_MIN_COV
require_var CFG_CALLING_PLOIDY
require_var CFG_CALLING_EMIT_DP
require_var CFG_SITES_SITE_MODE
require_var CFG_SITES_LOWCONF_REPR
require_var CFG_SITES_CONTIG_NAME
require_var CFG_SITES_CONTIG_LENGTH
require_var CFG_SITES_INSERTION_POLICY

INPUT_TABLE=$(resolve_path "$CFG_PROJECT_INPUT_TABLE")
OUTPUT_RESULT=$(resolve_path "$CFG_PATHS_OUTPUT_RESULT")
TEMP_DIR=$(resolve_path "$CFG_PATHS_TEMP")
VCF_DIR="$TEMP_DIR/vcf"
STATS_DIR="$TEMP_DIR/stats"
LOG_DIR="$PROJECT_ROOT/log"

if [[ ! -f "$INPUT_TABLE" ]]; then
    echo "[ERROR] 输入清单不存在: $INPUT_TABLE" >&2
    exit 1
fi

mkdir -p "$OUTPUT_RESULT" "$TEMP_DIR" "$VCF_DIR" "$STATS_DIR" "$LOG_DIR"

# ---- 断点续跑日志：唯一的完成状态来源 ----
LOCK_FILE="$LOG_DIR/.resume.lock"
SUCCESS_LOG="$LOG_DIR/success.log"
FAIL_LOG="$LOG_DIR/fail.log"
touch "$LOCK_FILE" "$SUCCESS_LOG" "$FAIL_LOG"

if [[ "${CFG_RUNTIME_OVERWRITE:-false}" == "true" ]]; then
    echo "[INFO] overwrite=true，清空 success.log 后全部重跑"
    : > "$SUCCESS_LOG"
fi

declare -A COMPLETED=()
while IFS=$'\t' read -r sample_id _; do
    [[ -n "$sample_id" ]] || continue
    COMPLETED["$sample_id"]=1
done < "$SUCCESS_LOG"

# ---- 供 worker 使用的共享参数 ----
export L2V_PROJECT_ROOT="$PROJECT_ROOT"
export L2V_PYTHON_BIN
L2V_PYTHON_BIN=$(resolve_path "$CFG_TOOLS_PYTHON_BIN")
export L2V_BGZIP_BIN
L2V_BGZIP_BIN=$(resolve_path "$CFG_TOOLS_BGZIP_BIN")
export L2V_TABIX_BIN
L2V_TABIX_BIN=$(resolve_path "$CFG_TOOLS_TABIX_BIN")
export L2V_VCF_DIR="$VCF_DIR"
export L2V_STATS_DIR="$STATS_DIR"
export L2V_TEMP_DIR="$TEMP_DIR"
export L2V_LOG_DIR="$LOG_DIR"
export L2V_MIN_QUAL="$CFG_CALLING_MIN_QUAL"
export L2V_MIN_COV="$CFG_CALLING_MIN_COV"
export L2V_PLOIDY="$CFG_CALLING_PLOIDY"
export L2V_EMIT_DP="$CFG_CALLING_EMIT_DP"
export L2V_SITE_MODE="$CFG_SITES_SITE_MODE"
export L2V_LOWCONF_REPR="$CFG_SITES_LOWCONF_REPR"
export L2V_CONTIG_NAME="$CFG_SITES_CONTIG_NAME"
export L2V_CONTIG_LENGTH="$CFG_SITES_CONTIG_LENGTH"
export L2V_MASK_REGION="${CFG_SITES_MASK_REGION:-}"
export L2V_INSERTION_POLICY="$CFG_SITES_INSERTION_POLICY"

# ---- 组装待处理列表：只跳过已在 success.log 中的样本 ----
PENDING_LIST="$TEMP_DIR/pending_samples.tsv"
: > "$PENDING_LIST"

total_count=0
skip_count=0
declare -A SEEN_SAMPLE=()
while IFS=$'\t' read -r log_path sample_id || [[ -n "${log_path:-}" ]]; do
    [[ -n "${log_path// /}" ]] || continue
    [[ "$log_path" == \#* ]] && continue
    if [[ -z "${sample_id:-}" ]]; then
        echo "[ERROR] 输入清单缺少第二列样本名: $log_path" >&2
        exit 1
    fi
    if [[ -n "${SEEN_SAMPLE[$sample_id]:-}" ]]; then
        echo "[ERROR] 输入清单中样本名重复: $sample_id" >&2
        exit 1
    fi
    SEEN_SAMPLE["$sample_id"]=1
    total_count=$((total_count + 1))
    if [[ -n "${COMPLETED[$sample_id]:-}" ]]; then
        skip_count=$((skip_count + 1))
        continue
    fi
    printf '%s\t%s\n' "$log_path" "$sample_id" >> "$PENDING_LIST"
done < "$INPUT_TABLE"

pending_count=$((total_count - skip_count))
echo "[INFO] 样本总数 $total_count，已完成跳过 $skip_count，本次待处理 $pending_count"

if [[ "$pending_count" -gt 0 ]]; then
    # 以整行（含制表符）为单位喂给 worker，避免路径含空格时被 xargs 切开；
    # -P 控制并行度，worker 内部自行写成功/失败日志
    xargs -r -d '\n' -P "$CFG_RUNTIME_JOBS" -I PENDING_LINE \
        bash "$PROJECT_ROOT/script/run_one_log2vcf.sh" PENDING_LINE \
        < "$PENDING_LIST"
fi

# ---- 汇总所有成功样本的转换统计为一张 tidy long 表 ----
SUMMARY_TSV="$OUTPUT_RESULT/1-1-log2vcf_stats.tsv"
printf 'sample_id\tmetric\tvalue\n' > "$SUMMARY_TSV"
while IFS=$'\t' read -r sample_id _; do
    [[ -n "$sample_id" ]] || continue
    sample_stats="$STATS_DIR/${sample_id}.stats.tsv"
    if [[ -f "$sample_stats" ]]; then
        tail -n +2 "$sample_stats" >> "$SUMMARY_TSV"
    fi
done < "$SUCCESS_LOG"

success_total=$(awk 'NF' "$SUCCESS_LOG" | wc -l)
fail_total=$(awk 'NF' "$FAIL_LOG" | sort -u | wc -l)
echo "[INFO] success.log 累计成功 $success_total 个样本，fail.log 累计失败 $fail_total 个样本"
echo "[INFO] 转换统计汇总: $SUMMARY_TSV"

if [[ "$success_total" -eq 0 ]]; then
    echo "[ERROR] 没有任何样本转换成功" >&2
    exit 1
fi

echo "[OK] 1-log2vcf finished."
