#!/usr/bin/env bash
# 步骤 1 的单样本 worker：转换一个 schmutzi 日志，并立即写断点续跑日志
# 由 pipe/1-log2vcf.sh 通过 xargs 并行调用，共享参数经 L2V_* 环境变量传入
# 参数：$1 = "<log绝对路径><TAB><样本名>"
set -uo pipefail

PENDING_LINE="${1:-}"
if [[ -z "$PENDING_LINE" ]]; then
    echo "[ERROR] worker 未收到待处理行" >&2
    exit 1
fi

IFS=$'\t' read -r LOG_PATH SAMPLE_ID <<< "$PENDING_LINE"
if [[ -z "${LOG_PATH:-}" || -z "${SAMPLE_ID:-}" ]]; then
    echo "[ERROR] 待处理行格式非法（应为 路径<TAB>样本名）: $PENDING_LINE" >&2
    exit 1
fi

LOCK_FILE="$L2V_LOG_DIR/.resume.lock"
SUCCESS_LOG="$L2V_LOG_DIR/success.log"
FAIL_LOG="$L2V_LOG_DIR/fail.log"
SAMPLE_ERR_LOG="$L2V_LOG_DIR/sample_errors.log"

# 成功日志格式固定为 sample_id<TAB>timestamp，追加时加锁避免并行写竞争
record_success() {
    local sample_id="$1"
    local timestamp
    timestamp="$(date -Iseconds)"
    flock "$LOCK_FILE" bash -c 'printf "%s\t%s\n" "$1" "$2" >> "$3"' _ \
        "$sample_id" "$timestamp" "$SUCCESS_LOG"
}

# 失败日志只记样本 ID，详细报错另写 sample_errors.log 便于排查
record_fail() {
    local sample_id="$1"
    local message="$2"
    flock "$LOCK_FILE" bash -c 'printf "%s\n" "$1" >> "$2"' _ \
        "$sample_id" "$FAIL_LOG"
    flock "$LOCK_FILE" bash -c 'printf "[%s] %s\t%s\n" "$(date -Iseconds)" "$1" "$2" >> "$3"' _ \
        "$sample_id" "$message" "$SAMPLE_ERR_LOG"
}

OUTPUT_VCF="$L2V_VCF_DIR/${SAMPLE_ID}.vcf.gz"
STATS_TSV="$L2V_STATS_DIR/${SAMPLE_ID}.stats.tsv"

MASK_ARGS=()
if [[ -n "${L2V_MASK_REGION:-}" ]]; then
    MASK_ARGS=(--mask-region "$L2V_MASK_REGION")
else
    MASK_ARGS=(--mask-region "")
fi

if error_output=$("$L2V_PYTHON_BIN" "$L2V_PROJECT_ROOT/python/1-1-log2vcf.py" \
        --log-path          "$LOG_PATH" \
        --sample-id         "$SAMPLE_ID" \
        --output-vcf        "$OUTPUT_VCF" \
        --stats-tsv         "$STATS_TSV" \
        --temp-dir          "$L2V_TEMP_DIR" \
        --bgzip-bin         "$L2V_BGZIP_BIN" \
        --tabix-bin         "$L2V_TABIX_BIN" \
        --min-qual          "$L2V_MIN_QUAL" \
        --min-cov           "$L2V_MIN_COV" \
        --ploidy            "$L2V_PLOIDY" \
        --emit-dp           "$L2V_EMIT_DP" \
        --site-mode         "$L2V_SITE_MODE" \
        --lowconf-repr      "$L2V_LOWCONF_REPR" \
        --contig-name       "$L2V_CONTIG_NAME" \
        --contig-length     "$L2V_CONTIG_LENGTH" \
        --insertion-policy  "$L2V_INSERTION_POLICY" \
        "${MASK_ARGS[@]}" 2>&1); then
    record_success "$SAMPLE_ID"
    echo "[OK] $SAMPLE_ID"
else
    # 失败样本不中断整批处理，下次运行时会因不在 success.log 中而自动重试
    record_fail "$SAMPLE_ID" "${error_output//$'\n'/ | }"
    echo "[FAIL] $SAMPLE_ID" >&2
fi

exit 0
