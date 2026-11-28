#!/usr/bin/env bash
# Nucmer pipeline — 主流水线
# 串联 Step 0-5：FASTA→CSV / NUCmer 比对 / TSV→VCF / 批量合并 / 列表合并 / N 值过滤
#
# 位点语义：单样本 VCF 写出全部位点——缺失写 ALT=N，参考写 ALT=.。Step 3 默认
# -m all 且不加 --missing-to-ref：同一 POS 的 N 与真实变异合成一行，避免 -m both
# 拆行后缺失样本被补成 0/0。Step 5 只把 N 换成 ./. 而不删行，
# 因此 0/0 与 ./. 在最终产物里始终可区分。
set -euo pipefail

# ── 定位项目根目录并加载配置 ─────────────────────────────────────────
PIPE_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
PROJECT_ROOT=$(cd "$PIPE_DIR/.." && pwd)
SCRIPT_DIR="$PIPE_DIR/script"
UI_SCRIPT="$SCRIPT_DIR/console_ui.sh"

usage() {
    cat <<EOF
Usage:
  bash pipe/pipeline.sh [1-pipeline-fasta→vcf.yaml]

Description:
  Run the nucmer pipeline. If no config path is provided,
  the script uses:
    $PROJECT_ROOT/conf/1-pipeline-fasta→vcf.yaml
EOF
}

if [[ "${1:-}" == "-h" || "${1:-}" == "--help" ]]; then
    usage
    exit 0
fi

CONFIG_PATH="${1:-$PROJECT_ROOT/conf/1-pipeline-fasta→vcf.yaml}"
if [[ "$CONFIG_PATH" != /* ]]; then
    CONFIG_PATH="$PROJECT_ROOT/$CONFIG_PATH"
fi

[[ -f "$CONFIG_PATH" ]] || { echo "[ERROR] Config not found: $CONFIG_PATH" >&2; exit 1; }
source "$SCRIPT_DIR/load_config.sh" "$CONFIG_PATH"
[[ -f "$UI_SCRIPT" ]] && source "$UI_SCRIPT"

# ── 路径解析辅助函数 ─────────────────────────────────────────────────
_resolve() {
    local p="$1"
    [[ "$p" = /* ]] && printf '%s\n' "$p" || printf '%s\n' "$PROJECT_ROOT/$p"
}

# ── 必需变量检查 ──────────────────────────────────────────────────────
for _var in CFG_PROJECT_BASE_DIR CFG_INPUT_FASTA_LIST CFG_OUTPUT_BASE \
            CFG_TOOLS_PYTHON_BIN \
            CFG_TOOLS_NUCMER CFG_TOOLS_DELTA_FILTER \
            CFG_TOOLS_SHOW_COORDS CFG_TOOLS_SHOW_SNPS \
            CFG_TOOLS_BGZIP CFG_TOOLS_TABIX \
            CFG_TOOLS_BCFTOOLS CFG_TOOLS_PARALLEL \
            CFG_TOOLS_RUN_FILTER \
            CFG_PATHS_REFERENCE CFG_PATHS_REFERENCE_CSV CFG_PATHS_LOG_DIR \
            CFG_SCRIPTS_FASTA_TO_CSV CFG_SCRIPTS_PROCESS CFG_SCRIPTS_VCF \
            CFG_OUTPUT_DELTA CFG_OUTPUT_COORDS CFG_OUTPUT_SNPS \
            CFG_OUTPUT_FINAL_CSV_N CFG_OUTPUT_VCF CFG_OUTPUT_ARCHIVE; do
    [[ -n "${!_var:-}" ]] || { echo "[ERROR] Missing config: $_var" >&2; exit 1; }
done

# ── 配置变量绑定 ──────────────────────────────────────────────────────
PYTHON_BIN="$CFG_TOOLS_PYTHON_BIN"
NUCMER="$CFG_TOOLS_NUCMER"
DELTA_FILTER="$CFG_TOOLS_DELTA_FILTER"
SHOW_COORDS="$CFG_TOOLS_SHOW_COORDS"
SHOW_SNPS="$CFG_TOOLS_SHOW_SNPS"
BGZIP="$CFG_TOOLS_BGZIP"
TABIX="$CFG_TOOLS_TABIX"
BCFTOOLS="$CFG_TOOLS_BCFTOOLS"
PARALLEL="$CFG_TOOLS_PARALLEL"
RUN_FILTER=$(_resolve "$CFG_TOOLS_RUN_FILTER")
CXX_BIN="${CFG_TOOLS_CXX_BIN:-g++}"
FASTA_LIST="$CFG_INPUT_FASTA_LIST"
SCRIPT_FASTA_TO_CSV=$(_resolve "$CFG_SCRIPTS_FASTA_TO_CSV")
SCRIPT_PROCESS=$(_resolve "$CFG_SCRIPTS_PROCESS")
SCRIPT_VCF=$(_resolve "$CFG_SCRIPTS_VCF")
REF=$(_resolve "$CFG_PATHS_REFERENCE")
REFERENCE_CSV=$(_resolve "$CFG_PATHS_REFERENCE_CSV")
VCF_LIST=$(_resolve "$CFG_PATHS_VCF_LIST")
LOG_DIR=$(_resolve "$CFG_PATHS_LOG_DIR")

OUTDIR="$CFG_OUTPUT_BASE"
DELTA_DIR="$OUTDIR/$CFG_OUTPUT_DELTA"
COORDS_DIR="$OUTDIR/$CFG_OUTPUT_COORDS"
OTHER_DIR="$OUTDIR/$CFG_OUTPUT_SNPS"
FINAL_CSV_N_DIR="$OUTDIR/$CFG_OUTPUT_FINAL_CSV_N"
VCF_OUTPUT_DIR="$OUTDIR/$CFG_OUTPUT_VCF"
ARCHIVE_DIR="$OUTDIR/$CFG_OUTPUT_ARCHIVE"

JOBS_NUCMER="${CFG_RUNTIME_JOBS_NUCMER:-16}"
JOBS_PROCESS="${CFG_RUNTIME_JOBS_PROCESS:-8}"
BATCH_SIZE="${CFG_RUNTIME_BATCH_SIZE:-500}"
THREADS_BCFTOOLS="${CFG_RUNTIME_THREADS_BCFTOOLS:-4}"
PARALLEL_MERGE="${CFG_RUNTIME_PARALLEL_MERGE:-8}"
THREADS_FILTER="${CFG_RUNTIME_THREADS_FILTER:-$(nproc)}"
KEEP_INTERMEDIATE_VCF="${CFG_RUNTIME_KEEP_INTERMEDIATE_VCF:-true}"
# Step 5：写入最终 VCF 头部的 absent-sites 语义声明，以及是否丢弃全缺失位点
ABSENT_SITES="${CFG_RUNTIME_ABSENT_SITES:-ref}"
DROP_ALL_MISSING="${CFG_RUNTIME_DROP_ALL_MISSING:-false}"
# Step 3：bcftools merge 的 -m 模式，以及是否用 --missing-to-ref 把缺行补成 0/0。
# -m both 会把同一 POS 的 N 与 indel 拆成两行，叠加 --missing-to-ref 时，
# 缺失样本会在另一行被错补成 0/0；单样本 VCF 已写全位点，无需补 0。
MERGE_MODE="${CFG_RUNTIME_MERGE_MODE:-all}"
MISSING_TO_REF="${CFG_RUNTIME_MISSING_TO_REF:-false}"

# ── 步骤开关（未配置时默认全部启用）─────────────────────────────────────
STEP0_ENABLED="${CFG_STEPS_STEP0:-true}"
STEP1_ENABLED="${CFG_STEPS_STEP1:-true}"
STEP2_ENABLED="${CFG_STEPS_STEP2:-true}"
STEP3_ENABLED="${CFG_STEPS_STEP3:-true}"
STEP4_ENABLED="${CFG_STEPS_STEP4:-true}"
STEP5_ENABLED="${CFG_STEPS_STEP5:-true}"

# ── 日志 / 断点续跑辅助函数 ───────────────────────────────────────────
log_info()  { printf '[%s] [INFO]  %s\n' "$(date '+%Y-%m-%d %H:%M:%S')" "$*"; }
log_error() { printf '[%s] [ERROR] %s\n' "$(date '+%Y-%m-%d %H:%M:%S')" "$*" >&2; }

log_info_ui() {
    if declare -F ui_info >/dev/null 2>&1; then
        ui_info "$1"
    else
        log_info "$1"
    fi
}

log_ok_ui() {
    if declare -F ui_ok >/dev/null 2>&1; then
        ui_ok "$1"
    else
        log_info "$1"
    fi
}

run_stage() {
    local step_id="$1"
    local title="$2"
    local fn_name="$3"

    if declare -F ui_stage_start >/dev/null 2>&1; then
        ui_stage_start "$step_id" "$title"
    fi

    "$fn_name"

    if declare -F ui_stage_end >/dev/null 2>&1; then
        ui_stage_end "$step_id" "$title"
    fi
}

ensure_runtime_dirs() {
    local required_dirs=(
        "$DELTA_DIR"
        "$COORDS_DIR"
        "$OTHER_DIR"
        "$FINAL_CSV_N_DIR"
        "$VCF_OUTPUT_DIR"
        "$ARCHIVE_DIR"
        "$LOG_DIR/step1"
        "$LOG_DIR/step2"
        "$LOG_DIR/step3"
    )

    local dir
    for dir in "${required_dirs[@]}"; do
        if ! mkdir -p "$dir"; then
            log_error "Failed to create directory: $dir"
            return 1
        fi
    done
    touch "$LOG_DIR/stage_success.log"
}

# 并行安全的日志写入（flock 保护）
_log_sample() {
    local step="$1" status="$2" sample="$3"
    local logfile="$LOG_DIR/$step/${status}.log"
    local lockfile="$LOG_DIR/$step/.${status}.lock"
    (
        flock -x 200
        if [[ "$status" == "success" ]]; then
            printf '%s\t%s\n' "$sample" "$(date -Iseconds)" >> "$logfile"
        else
            printf '%s\n' "$sample" >> "$logfile"
        fi
    ) 200>"$lockfile"
}

# 检查样本是否已在 success.log 第一列中（精确匹配）
_is_done() {
    local step="$1" sample="$2"
    local logfile="$LOG_DIR/$step/success.log"
    [[ -f "$logfile" ]] || return 1
    awk -F'\t' -v s="$sample" '$1 == s { found=1; exit } END { exit !found }' "$logfile"
}

# ── 阶段级断点续跑：以「输入指纹」为准，而非「是否跑过一次」 ──────────────
#
# step3/4/5 的产物是全体样本的函数，而不是单个样本的函数。若只记录「跑过」，
# 追加样本后 step1/step2 会处理新样本、step3 却整段跳过，最终 VCF 悄悄仍是旧的。
# 因此这里把决定输出内容的全部输入压成一个指纹存入日志第三列，指纹不同即重跑。
#
# 注意：旧版 stage_success.log 只有两列（无指纹），与任何指纹都不匹配，
# 因此升级后首次运行会重跑这些阶段一次，属预期行为。

# 由任意个输入片段计算指纹
_stage_fingerprint() {
    printf '%s\n' "$@" | sha1sum | cut -c1-16
}

# 取文件的规模+时间戳作为指纹片段（避免对大 VCF 做全文件哈希）
_file_stamp() {
    local path="$1"
    if [[ -f "$path" ]]; then
        stat -c '%n:%s:%Y' "$path"
    else
        printf '%s:missing\n' "$path"
    fi
}

_is_stage_done() {
    local stage="$1" fingerprint="${2:-}"
    local logfile="$LOG_DIR/stage_success.log"
    [[ -f "$logfile" ]] || return 1
    awk -F'\t' -v s="$stage" -v fp="$fingerprint" '
        $1 == s && $3 == fp { found=1; exit }
        END { exit !found }' "$logfile"
}

_mark_stage_done() {
    local stage="$1" fingerprint="${2:-}"
    (
        flock -x 200
        printf '%s\t%s\t%s\n' "$stage" "$(date -Iseconds)" "$fingerprint" \
            >> "$LOG_DIR/stage_success.log"
    ) 200>"$LOG_DIR/.stage_success.lock"
}

# ═══════════════════════════════════════════════════════════════════════
# Step 0: FASTA → 参考 CSV
# ═══════════════════════════════════════════════════════════════════════
step0_fasta_to_csv() {
    log_info "=== Step 0: FASTA → reference CSV ==="

    # 指纹取参考 FASTA 的规模时间戳与输出路径：换了参考就必须重新生成
    local fingerprint
    fingerprint=$(_stage_fingerprint "$(_file_stamp "$REF")" "$REFERENCE_CSV")

    if _is_stage_done "step0" "$fingerprint"; then
        log_info "[SKIP] Step 0 already completed (fingerprint unchanged)"
        return 0
    fi

    "$PYTHON_BIN" "$SCRIPT_FASTA_TO_CSV" \
        --input  "$REF" \
        --output "$REFERENCE_CSV"
    log_info "Reference CSV generated: $REFERENCE_CSV"

    _mark_stage_done "step0" "$fingerprint"
}

# ═══════════════════════════════════════════════════════════════════════
# Step 1: NUCmer 比对（并行，断点续跑）
# ═══════════════════════════════════════════════════════════════════════
_nucmer_one_sample() {
    local query="$1"
    local sample
    sample=$(basename "$query" .fasta)
    local prefix="${sample}_vs_ref"

    # 已完成样本由主脚本预先过滤（见 step1_nucmer），此处不再逐样本扫日志：
    # 原先每个样本都要 fork 一次 awk 全表扫描 success.log，样本量大时是 O(N²)。
    log_info "[START] step1 $sample"

    "$NUCMER" --maxmatch \
        --prefix="$DELTA_DIR/$prefix" "$REF" "$query" || {
        _log_sample step1 fail "$sample"
        log_error "nucmer failed: $sample"
        return 1
    }

    "$DELTA_FILTER" -r -q \
        "$DELTA_DIR/${prefix}.delta" > "$DELTA_DIR/${prefix}.cluster.delta" || {
        _log_sample step1 fail "$sample"; return 1
    }

    "$SHOW_COORDS" -rclT \
        "$DELTA_DIR/${prefix}.cluster.delta" > "$COORDS_DIR/${prefix}.coords.tsv" || {
        _log_sample step1 fail "$sample"; return 1
    }

    "$SHOW_SNPS" -ClrT \
        "$DELTA_DIR/${prefix}.cluster.delta" > "$OTHER_DIR/${prefix}.snps.tsv" || {
        _log_sample step1 fail "$sample"; return 1
    }

    _log_sample step1 success "$sample"
    log_info "[DONE] step1 $sample"
}

export -f _nucmer_one_sample _is_done _log_sample log_info log_error
export REF DELTA_DIR COORDS_DIR OTHER_DIR LOG_DIR PYTHON_BIN FASTA_LIST
export NUCMER DELTA_FILTER SHOW_COORDS SHOW_SNPS

step1_nucmer() {
    log_info "=== Step 1: NUCmer comparison ==="

    [[ -f "$FASTA_LIST" ]] || { log_error "FASTA list not found: $FASTA_LIST"; return 1; }

    local fasta_count
    fasta_count=$(grep -c '[^[:space:]]' "$FASTA_LIST" 2>/dev/null || echo 0)
    log_info "Found $fasta_count FASTA files in $FASTA_LIST"
    [[ "$fasta_count" -gt 0 ]] || { log_error "No FASTA files found in $FASTA_LIST"; return 1; }

    # 一次性把 success.log 读入关联数组，再过滤出待处理样本；
    # 完成判定仍然只依据 success.log 第一列，不扫描任何输出目录。
    local -A completed=()
    if [[ -f "$LOG_DIR/step1/success.log" ]]; then
        while IFS=$'\t' read -r done_sample _; do
            [[ -n "$done_sample" ]] && completed["$done_sample"]=1
        done < "$LOG_DIR/step1/success.log"
    fi

    local pending_list="$LOG_DIR/step1/pending.txt"
    : > "$pending_list"
    local skipped=0
    while IFS= read -r fasta_path; do
        [[ -n "${fasta_path// /}" ]] || continue
        local sample
        sample=$(basename "$fasta_path" .fasta)
        if [[ -n "${completed[$sample]:-}" ]]; then
            skipped=$((skipped + 1))
            continue
        fi
        printf '%s\n' "$fasta_path" >> "$pending_list"
    done < <(grep '[^[:space:]]' "$FASTA_LIST")

    local pending_count
    pending_count=$(wc -l < "$pending_list")
    log_info "Step 1: $skipped already done, $pending_count to process"

    # 记录 fail.log 当前行数作为水位线：只统计本轮新产生的失败。
    # fail.log 是历史累积的，若某个失败样本后来被移出输入清单，
    # 旧实现会把它一直算作失败、永久阻塞流程。
    local fail_watermark=0
    [[ -f "$LOG_DIR/step1/fail.log" ]] && fail_watermark=$(wc -l < "$LOG_DIR/step1/fail.log")

    if (( pending_count > 0 )); then
        # 加 || true：GNU parallel 在有任务失败时返回非零，而 set -e + pipefail
        # 会让脚本当场退出，下面的失败汇总就成了永远执行不到的死代码。
        # 逐样本 continue-on-error、跑完再统一报错，才是这里要的行为。
        "$PARALLEL" --bar -j "$JOBS_NUCMER" _nucmer_one_sample {} < "$pending_list" || true
    fi

    local real_fail_count=0
    if [[ -f "$LOG_DIR/step1/fail.log" ]]; then
        # 重新载入本轮新增的成功记录，避免把「重试后已成功」的样本算作失败
        while IFS=$'\t' read -r done_sample _; do
            [[ -n "$done_sample" ]] && completed["$done_sample"]=1
        done < "$LOG_DIR/step1/success.log"
        while IFS= read -r sample; do
            [[ -n "$sample" ]] || continue
            [[ -n "${completed[$sample]:-}" ]] || (( real_fail_count++ )) || true
        done < <(tail -n +$((fail_watermark + 1)) "$LOG_DIR/step1/fail.log" | sort -u)
    fi
    if (( real_fail_count > 0 )); then
        log_error "Step 1: $real_fail_count sample(s) failed — see $LOG_DIR/step1/fail.log"
        return 1
    fi
}

# ═══════════════════════════════════════════════════════════════════════
# Step 2: TSV → VCF（按样本并行，断点续跑）
# ═══════════════════════════════════════════════════════════════════════
_step2_one_sample() {
    local sample="$1"

    # 已完成样本由主脚本预先过滤（见 step2_tsv2vcf），此处不再逐样本扫日志
    log_info "[START] step2 $sample"

    # SNP 解析 + 变异标准化 + 覆盖度 + N 补全（合并为单步，内存流转，唯一落盘）
    "$PYTHON_BIN" "$SCRIPT_PROCESS" \
        --snps-tsv      "$OTHER_DIR/${sample}_vs_ref.snps.tsv" \
        --coords-tsv    "$COORDS_DIR/${sample}_vs_ref.coords.tsv" \
        --reference-csv "$REFERENCE_CSV" \
        --output-dir    "$FINAL_CSV_N_DIR" || {
        _log_sample step2 fail "$sample"; return 1
    }

    # CSV → VCF.gz（bgzip + tabix，路径由配置指定）
    "$PYTHON_BIN" "$SCRIPT_VCF" \
        "$FINAL_CSV_N_DIR/${sample}.csv" "$VCF_OUTPUT_DIR" "$REFERENCE_CSV" \
        --bgzip "$BGZIP" --tabix "$TABIX" || {
        _log_sample step2 fail "$sample"; return 1
    }

    _log_sample step2 success "$sample"
    log_info "[DONE] step2 $sample"
}

export -f _step2_one_sample
export FINAL_CSV_N_DIR VCF_OUTPUT_DIR REFERENCE_CSV BGZIP TABIX
export SCRIPT_PROCESS SCRIPT_VCF

step2_tsv2vcf() {
    log_info "=== Step 2: TSV → VCF ==="

    local samples_file="$LOG_DIR/step1/success.log"
    [[ -f "$samples_file" ]] || {
        log_error "Step 1 success.log not found: $samples_file"
        return 1
    }

    # 同 step1：一次性载入完成集合，预过滤出待处理样本
    local -A completed=()
    if [[ -f "$LOG_DIR/step2/success.log" ]]; then
        while IFS=$'\t' read -r done_sample _; do
            [[ -n "$done_sample" ]] && completed["$done_sample"]=1
        done < "$LOG_DIR/step2/success.log"
    fi

    local pending_list="$LOG_DIR/step2/pending.txt"
    : > "$pending_list"
    local skipped=0
    while IFS=$'\t' read -r sample _; do
        [[ -n "$sample" ]] || continue
        if [[ -n "${completed[$sample]:-}" ]]; then
            skipped=$((skipped + 1))
            continue
        fi
        printf '%s\n' "$sample" >> "$pending_list"
    done < "$samples_file"

    local pending_count
    pending_count=$(wc -l < "$pending_list")
    log_info "Step 2: $skipped already done, $pending_count to process"

    # 记录 fail.log 当前行数作为水位线：只统计本轮新产生的失败。
    # fail.log 是历史累积的，若某个失败样本后来被移出输入清单，
    # 旧实现会把它一直算作失败、永久阻塞流程。
    local fail_watermark=0
    [[ -f "$LOG_DIR/step2/fail.log" ]] && fail_watermark=$(wc -l < "$LOG_DIR/step2/fail.log")

    if (( pending_count > 0 )); then
        "$PARALLEL" -j "$JOBS_PROCESS" _step2_one_sample {} < "$pending_list" || true
    fi

    local real_fail_count=0
    if [[ -f "$LOG_DIR/step2/fail.log" ]]; then
        while IFS=$'\t' read -r done_sample _; do
            [[ -n "$done_sample" ]] && completed["$done_sample"]=1
        done < "$LOG_DIR/step2/success.log"
        while IFS= read -r sample; do
            [[ -n "$sample" ]] || continue
            [[ -n "${completed[$sample]:-}" ]] || (( real_fail_count++ )) || true
        done < <(tail -n +$((fail_watermark + 1)) "$LOG_DIR/step2/fail.log" | sort -u)
    fi
    if (( real_fail_count > 0 )); then
        log_error "Step 2: $real_fail_count sample(s) failed — see $LOG_DIR/step2/fail.log"
        return 1
    fi
}

# ═══════════════════════════════════════════════════════════════════════
# Step 3: 两阶段批量 VCF 合并（对应原 5-1_merge.sh）
# ═══════════════════════════════════════════════════════════════════════
# 由配置生成 bcftools merge 的合并策略参数（结果写入 MERGE_POLICY_ARGS 数组）
_merge_policy_args() {
    MERGE_POLICY_ARGS=(-m "$MERGE_MODE")
    if [[ "$MISSING_TO_REF" == "true" ]]; then
        MERGE_POLICY_ARGS+=(--missing-to-ref)
    fi
}

_merge_one_batch() {
    local batch_file="$1"
    # 批次 id 取自批次文件内容的哈希，而非顺序号。顺序号会在样本增删或
    # batch_size 变化时被复用：内容已经变了、id 却没变，续跑就会跳过合并
    # 而沿用内容过期的 partial。用内容哈希后，内容变则 id 变（自动重算），
    # 内容不变则 id 不变（继续复用），两边都对。
    local batch_num
    batch_num=$(basename "$batch_file" .txt)
    batch_num="${batch_num#batch_}"
    local batch_id="batch_${batch_num}"
    local partial="$ARCHIVE_DIR/partial_${batch_num}.vcf.gz"
    local invalid_log="$LOG_DIR/step3/invalid_vcf.log"
    local work_batch="${batch_file}.work"

    if _is_done "step3" "$batch_id"; then
        log_info "[SKIP] step3 $batch_id"
        return 0
    fi

    cp "$batch_file" "$work_batch"
    log_info "Merging batch $batch_num ..."

    local attempt=0 merge_ok=0
    while (( attempt < 50 )); do
        (( attempt++ )) || true

        # 检查批次中还有多少有效行
        local vcf_count
        vcf_count=$(wc -l < "$work_batch" 2>/dev/null || echo 0)
        if (( vcf_count == 0 )); then
            log_info "[WARN] batch $batch_num: all VCF files were invalid, skipping batch"
            rm -f "$work_batch"
            _log_sample step3 success "$batch_id"
            return 0
        fi

        local stderr_tmp
        stderr_tmp=$(mktemp)
        rm -f "$partial"

        # bcftools merge 在只有一个输入文件时会直接报错拒绝
        # （"Expected two or more files to merge"）。当样本总数除以 batch_size
        # 余 1 时最后一批恰好只有一个文件，必须显式放行。
        local merge_single=()
        if (( vcf_count == 1 )); then
            merge_single+=(--force-single)
        fi

        _merge_policy_args
        "$BCFTOOLS" merge \
            --threads     "$THREADS_BCFTOOLS" \
            --file-list   "$work_batch" \
            "${MERGE_POLICY_ARGS[@]}" \
            --force-samples \
            "${merge_single[@]}" \
            -Oz -o "$partial" 2>"$stderr_tmp"
        local rc=$?

        if (( rc == 0 )); then
            rm -f "$stderr_tmp" "$work_batch"
            merge_ok=1
            break
        fi

        # 从 stderr 解析出无法打开的 VCF 文件路径
        local bad_vcfs
        bad_vcfs=$(grep -oP '(?<=Failed to open )[^:]+' "$stderr_tmp" 2>/dev/null \
            | sed 's/[[:space:]]*$//' || true)
        rm -f "$stderr_tmp"

        if [[ -z "$bad_vcfs" ]]; then
            # 无法识别具体问题文件，直接报错
            rm -f "$work_batch"
            _log_sample step3 fail "$batch_id"
            log_error "bcftools merge failed: batch $batch_num (cannot identify bad VCF)"
            return 1
        fi

        # 记录并从工作批次中剔除问题文件
        while IFS= read -r bad_vcf; do
            [[ -z "$bad_vcf" ]] && continue
            log_info "[WARN] batch $batch_num attempt $attempt: removing invalid VCF: $bad_vcf"
            (
                flock -x 200
                printf '%s\t%s\t%s\n' "$(date -Iseconds)" "batch_${batch_num}" "$bad_vcf" \
                    >> "$invalid_log"
            ) 200>"$LOG_DIR/step3/.invalid_vcf.lock"
            grep -vF "$bad_vcf" "$work_batch" > "${work_batch}.tmp" \
                && mv "${work_batch}.tmp" "$work_batch" \
                || true
        done <<< "$bad_vcfs"
    done

    rm -f "$work_batch"

    if (( merge_ok == 0 )); then
        _log_sample step3 fail "$batch_id"
        log_error "bcftools merge failed: batch $batch_num (exceeded max retries)"
        return 1
    fi

    "$BCFTOOLS" index --threads "$THREADS_BCFTOOLS" "$partial" || {
        _log_sample step3 fail "$batch_id"
        return 1
    }
    _log_sample step3 success "$batch_id"
}

export -f _merge_one_batch _merge_policy_args
export THREADS_BCFTOOLS ARCHIVE_DIR BCFTOOLS LOG_DIR MERGE_MODE MISSING_TO_REF

step3_merge() {
    log_info "=== Step 3: Batch VCF merge ==="

    local batch_dir="$ARCHIVE_DIR/batch_files"
    local vcf_list_file="$ARCHIVE_DIR/vcf_list.txt"
    mkdir -p "$batch_dir"

    # 从 step2 success.log 构建 VCF 列表（禁止扫盘）
    local step2_log="$LOG_DIR/step2/success.log"
    [[ -f "$step2_log" ]] || {
        log_error "Step 2 success.log not found: $step2_log"
        return 1
    }

    awk -F'\t' '{print $1}' "$step2_log" \
        | sort -u \
        | awk -v dir="$VCF_OUTPUT_DIR" '{print dir "/" $1 ".vcf.gz"}' \
        > "$vcf_list_file"

    local total
    total=$(wc -l < "$vcf_list_file")
    log_info "Found $total samples from step2 log"
    [[ "$total" -gt 0 ]] || { log_error "No samples in step2 success.log"; return 1; }

    # 阶段指纹 = 参与合并的样本集合 + 批次大小 + 合并策略。任一变化都会
    # 改变指纹，从而自动重跑本阶段——这正是「加了样本最终 VCF 却没更新」的修复点。
    local fingerprint
    fingerprint=$(_stage_fingerprint "$(sha1sum "$vcf_list_file" | cut -c1-40)" "$BATCH_SIZE" \
                                     "$MERGE_MODE" "$MISSING_TO_REF")
    if _is_stage_done "step3" "$fingerprint"; then
        log_info "[SKIP] Step 3 already completed (sample set and batch size unchanged)"
        rm -rf "$batch_dir"
        return 0
    fi

    # 按批次分组：批次文件以内容哈希命名，同时登记该批次对应的 partial 路径，
    # 最终合并时直接用这份清单，不再 ls 扫盘（避免捞进上一轮残留的 partial）。
    local partial_list="$ARCHIVE_DIR/partial_list.txt"
    : > "$partial_list"

    local batch_counter=0 file_counter=0
    local current_batch="$batch_dir/current_batch.txt"
    : > "$current_batch"

    _seal_batch() {
        local hash
        hash=$(sha1sum "$current_batch" | cut -c1-12)
        mv "$current_batch" "$batch_dir/batch_${hash}.txt"
        printf '%s\n' "$ARCHIVE_DIR/partial_${hash}.vcf.gz" >> "$partial_list"
        : > "$current_batch"
    }

    while IFS= read -r vcf; do
        printf '%s\n' "$vcf" >> "$current_batch"
        (( file_counter++ )) || true
        if (( file_counter == BATCH_SIZE )); then
            (( batch_counter++ )) || true
            _seal_batch
            file_counter=0
        fi
    done < "$vcf_list_file"

    if (( file_counter > 0 )); then
        (( batch_counter++ )) || true
        _seal_batch
    else
        rm -f "$current_batch"
    fi

    log_info "Created $batch_counter batch(es)"

    # 并行处理各批次（含断点续跑）；同 step1/2，失败不当场中断，跑完统一汇总
    "$PARALLEL" -j "$PARALLEL_MERGE" _merge_one_batch ::: "$batch_dir"/batch_*.txt || true
    rm -rf "$batch_dir"

    # 检查批次失败（排除已重试成功的）
    local batch_fail_count=0
    if [[ -f "$LOG_DIR/step3/fail.log" ]]; then
        while IFS= read -r batch_id; do
            [[ -n "$batch_id" ]] || continue
            _is_done "step3" "$batch_id" || (( batch_fail_count++ )) || true
        done < "$LOG_DIR/step3/fail.log"
    fi
    if (( batch_fail_count > 0 )); then
        log_error "Step 3: $batch_fail_count batch(es) failed — see $LOG_DIR/step3/fail.log"
        return 1
    fi

    # 合并所有 partial → merged.vcf.gz
    # 清单来自上面登记的本轮批次，不用 ls 扫盘；仅剔除「整批 VCF 全部无效」
    # 而未产出文件的批次。
    log_info "Merging all partial VCFs ..."
    local partial_list="$ARCHIVE_DIR/partial_list.txt"
    local valid_list="$ARCHIVE_DIR/partial_list.valid.txt"
    : > "$valid_list"
    while IFS= read -r partial_path; do
        [[ -n "$partial_path" ]] || continue
        if [[ -f "$partial_path" ]]; then
            printf '%s\n' "$partial_path" >> "$valid_list"
        else
            log_info "[WARN] partial 不存在（该批次可能整批无效），跳过: $partial_path"
        fi
    done < "$partial_list"
    mv "$valid_list" "$partial_list"

    local partial_count
    partial_count=$(wc -l < "$partial_list")
    [[ "$partial_count" -gt 0 ]] || { log_error "没有任何可用的 partial VCF"; return 1; }

    if (( partial_count == 1 )); then
        # 只有 1 个批次，直接重命名即可
        local single_partial
        single_partial=$(head -1 "$partial_list")
        if [[ "$KEEP_INTERMEDIATE_VCF" == "true" ]]; then
            cp "$single_partial" "$ARCHIVE_DIR/merged.vcf.gz"
            cp "${single_partial}.csi" "$ARCHIVE_DIR/merged.vcf.gz.csi" 2>/dev/null || \
                "$BCFTOOLS" index --threads "$THREADS_BCFTOOLS" "$ARCHIVE_DIR/merged.vcf.gz"
        else
            mv "$single_partial" "$ARCHIVE_DIR/merged.vcf.gz"
            mv "${single_partial}.csi" "$ARCHIVE_DIR/merged.vcf.gz.csi" 2>/dev/null || \
                "$BCFTOOLS" index --threads "$THREADS_BCFTOOLS" "$ARCHIVE_DIR/merged.vcf.gz"
        fi
    else
        _merge_policy_args
        "$BCFTOOLS" merge \
            --force-samples \
            "${MERGE_POLICY_ARGS[@]}" \
            --threads    "$THREADS_BCFTOOLS" \
            --file-list  "$partial_list" \
            -Oz -o "$ARCHIVE_DIR/merged.vcf.gz"
        "$BCFTOOLS" index --threads "$THREADS_BCFTOOLS" "$ARCHIVE_DIR/merged.vcf.gz"
        if [[ "$KEEP_INTERMEDIATE_VCF" == "true" ]]; then
            log_info "Keeping intermediate VCF files: $ARCHIVE_DIR/partial_*.vcf.gz"
        else
            while IFS= read -r partial_path; do
                [[ -n "$partial_path" ]] || continue
                rm -f "$partial_path" "${partial_path}.csi"
            done < "$partial_list"
        fi
    fi
    # 保留 partial_list.txt 便于排查本轮实际合并了哪些批次

    log_info "Final merged VCF: $ARCHIVE_DIR/merged.vcf.gz"
    _mark_stage_done "step3" "$fingerprint"
}

# ═══════════════════════════════════════════════════════════════════════
# Step 4: 基于列表的 VCF 合并（对应原 5-2_merge.sh）
# ═══════════════════════════════════════════════════════════════════════
step4_merge_list() {
    log_info "=== Step 4: List-based VCF merge ==="

    # 检查列表存在且有实际内容（非注释行）
    local vcf_count
    vcf_count=$(grep -cv '^[[:space:]]*\(#\|$\)' "$VCF_LIST" 2>/dev/null || true)
    if [[ "$vcf_count" -eq 0 ]]; then
        log_info "VCF list is empty, skipping step 4"
        return 0
    fi

    # 指纹取待合并清单的内容：清单改了就重跑
    local fingerprint
    fingerprint=$(_stage_fingerprint "$(sha1sum "$VCF_LIST" | cut -c1-40)")
    if _is_stage_done "step4" "$fingerprint"; then
        log_info "[SKIP] Step 4 already completed (VCF list unchanged)"
        return 0
    fi

    log_info "Merging $vcf_count VCF files from $VCF_LIST ..."

    # 校验所有 VCF 文件存在
    while IFS= read -r vcf_file; do
        [[ -z "$vcf_file" || "$vcf_file" =~ ^[[:space:]]*# ]] && continue
        [[ -f "$vcf_file" ]] || { log_error "VCF file not found: $vcf_file"; return 1; }
    done < "$VCF_LIST"

    "$BCFTOOLS" merge \
        --file-list   "$VCF_LIST" \
        --output-type z \
        --output      "$OUTDIR/merged_list.vcf.gz" \
        --threads     "$THREADS_BCFTOOLS"

    "$BCFTOOLS" index "$OUTDIR/merged_list.vcf.gz" --threads "$THREADS_BCFTOOLS"
    log_info "List merge complete: $OUTDIR/merged_list.vcf.gz"

    _mark_stage_done "step4" "$fingerprint"
}

# ═══════════════════════════════════════════════════════════════════════
# Step 5: N 值过滤（C++ 多线程版）
# ═══════════════════════════════════════════════════════════════════════
step5_filter_n() {
    log_info "=== Step 5: N-value filtering (C++) ==="

    local input_vcf="$ARCHIVE_DIR/merged.vcf.gz"
    local output_vcf="$ARCHIVE_DIR/merged_clean.vcf.gz"

    [[ -f "$input_vcf" ]] || {
        log_error "Step 5 input not found: $input_vcf"
        return 1
    }

    # 指纹取输入 VCF 的规模与时间戳，外加影响输出内容的过滤参数与过滤器源码：
    # step3 重新产出 merged.vcf.gz、或过滤逻辑/参数变化后，本步都会重跑
    local fingerprint
    fingerprint=$(_stage_fingerprint "$(_file_stamp "$input_vcf")" \
                                     "$(_file_stamp "$(dirname "$RUN_FILTER")/5-1-filter_n_alts.cpp")" \
                                     "$ABSENT_SITES" "$DROP_ALL_MISSING")
    if _is_stage_done "step5" "$fingerprint"; then
        log_info "[SKIP] Step 5 already completed (input unchanged)"
        return 0
    fi

    [[ -f "$RUN_FILTER" ]] || {
        log_error "run_filter not found: $RUN_FILTER"
        return 1
    }

    log_info "Input  : $input_vcf"
    log_info "Output : $output_vcf"
    log_info "Threads: $THREADS_FILTER"
    log_info "absent-sites: $ABSENT_SITES / drop-all-missing: $DROP_ALL_MISSING"

    # run_filter 内部用裸命令名调用 bgzip/tabix/bcftools，
    # 临时将工具目录置于 PATH 最前以确保调用正确版本
    local tool_dir
    tool_dir="$(dirname "$BGZIP")"
    PATH="$tool_dir:$PATH" CXX_BIN="$CXX_BIN" bash "$RUN_FILTER" \
        "$input_vcf" "$output_vcf" "$THREADS_FILTER" \
        "$ABSENT_SITES" "$DROP_ALL_MISSING" || {
        log_error "N-value filtering failed"
        return 1
    }

    log_info "N-value filtering complete: $output_vcf"
    _mark_stage_done "step5" "$fingerprint"
}

# ═══════════════════════════════════════════════════════════════════════
# 主入口
# ═══════════════════════════════════════════════════════════════════════
main() {
    if declare -F ui_logo >/dev/null 2>&1; then
        ui_logo
        ui_section "Nucmer Pipeline" "Whole-genome comparison and merged VCF generation"
        ui_kv "Project root" "$PROJECT_ROOT"
        ui_kv "Reference" "$REF"
        ui_kv "Input FASTA list" "$FASTA_LIST"
        ui_kv "Output dir" "$OUTDIR"
        ui_kv "Jobs nucmer" "$JOBS_NUCMER"
        ui_kv "Jobs process" "$JOBS_PROCESS"
    fi

    log_info_ui "Nucmer pipeline starting"
    run_stage "Setup" "Prepare output and log directories" ensure_runtime_dirs

    if [[ "$STEP0_ENABLED" == "true" ]]; then
        run_stage "Step 0" "FASTA to reference CSV" step0_fasta_to_csv
    else
        log_info "[SKIP] Step 0 disabled in config"
    fi

    if [[ "$STEP1_ENABLED" == "true" ]]; then
        run_stage "Step 1" "NUCmer comparison" step1_nucmer
    else
        log_info "[SKIP] Step 1 disabled in config"
    fi

    if [[ "$STEP2_ENABLED" == "true" ]]; then
        run_stage "Step 2" "TSV to VCF conversion" step2_tsv2vcf
    else
        log_info "[SKIP] Step 2 disabled in config"
    fi

    if [[ "$STEP3_ENABLED" == "true" ]]; then
        run_stage "Step 3" "Batch VCF merge" step3_merge
    else
        log_info "[SKIP] Step 3 disabled in config"
    fi

    # Step 4：开关关闭 > 列表为空 > 正常执行（优先级递减）
    if [[ "$STEP4_ENABLED" != "true" ]]; then
        log_info "[SKIP] Step 4 disabled in config"
    else
        local list_count=0
        [[ -f "$VCF_LIST" ]] && \
            list_count=$(grep -cv '^[[:space:]]*\(#\|$\)' "$VCF_LIST" 2>/dev/null || true)
        if (( list_count > 0 )); then
            run_stage "Step 4" "List-based VCF merge" step4_merge_list
        else
            if declare -F ui_warn >/dev/null 2>&1; then
                ui_warn "VCF list absent or empty; skipping Step 4"
            else
                log_info "VCF list absent or empty — skipping step 4"
            fi
        fi
    fi

    if [[ "$STEP5_ENABLED" == "true" ]]; then
        run_stage "Step 5" "N-value filtering" step5_filter_n
    else
        log_info "[SKIP] Step 5 disabled in config"
    fi

    log_ok_ui "Nucmer pipeline complete."
}

main "$@"
