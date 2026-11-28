#!/usr/bin/env bash
# GVCF → VCF pipeline
# Step 0: 统计全样本首个 REF 非 N 位点
# Step 1: 批量 GVCF → 每样本精简 VCF（并行，断点续跑）
# Step 3: 两阶段批量 VCF 合并
# Step 5: N 值过滤（C++ 多线程，不删除位点）
#
# 位点语义：单样本 VCF 是 all-sites 的稀疏编码——缺失写 ALT=N，未写出的位点表示有
# 覆盖且等于参考，由 --missing-to-ref 补成 0/0。Step 3 默认 -m all，同一 POS 的 N 与
# 真实变异合成一行，避免 -m both 拆行后缺失样本被补成 0/0。Step 5 只把 N 换成 ./.
# 而不删行，因此 0/0 与 ./. 在最终产物里始终可区分。
set -euo pipefail

# ── 定位项目根目录并加载配置 ─────────────────────────────────────────
PIPE_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
PROJECT_ROOT=$(cd "$PIPE_DIR/.." && pwd)
SCRIPT_DIR="$PIPE_DIR/script"

usage() {
    cat <<EOF
Usage:
  bash pipe/2-pipeline-gvcf→vcf.sh [2-pipeline-gvcf→vcf.yaml]

Description:
  将 GVCF 文件批量转换为精简 VCF，再合并并过滤 N 值。
  若不指定配置路径，则默认使用：
    $PROJECT_ROOT/conf/2-pipeline-gvcf→vcf.yaml
EOF
}

if [[ "${1:-}" == "-h" || "${1:-}" == "--help" ]]; then
    usage
    exit 0
fi

CONFIG_PATH="${1:-$PROJECT_ROOT/conf/2-pipeline-gvcf→vcf.yaml}"
if [[ "$CONFIG_PATH" != /* ]]; then
    CONFIG_PATH="$PROJECT_ROOT/$CONFIG_PATH"
fi

[[ -f "$CONFIG_PATH" ]] || { echo "[ERROR] 配置文件不存在: $CONFIG_PATH" >&2; exit 1; }
source "$SCRIPT_DIR/load_config.sh" "$CONFIG_PATH"

# ── 路径解析辅助（相对路径相对于 PROJECT_ROOT）────────────────────────
_resolve() {
    local p="$1"
    [[ "$p" = /* ]] && printf '%s\n' "$p" || printf '%s\n' "$PROJECT_ROOT/$p"
}

# ── 必需变量检查 ──────────────────────────────────────────────────────
for _var in CFG_PROJECT_BASE_DIR CFG_INPUT_GVCF_LIST \
            CFG_TOOLS_PYTHON_BIN \
            CFG_TOOLS_BGZIP CFG_TOOLS_TABIX \
            CFG_TOOLS_BCFTOOLS CFG_TOOLS_PARALLEL \
            CFG_TOOLS_RUN_FILTER \
            CFG_PATHS_REFERENCE_FASTA CFG_PATHS_LOG_DIR \
            CFG_SCRIPTS_GVCF_TO_VCF \
            CFG_OUTPUT_BASE CFG_OUTPUT_VCF CFG_OUTPUT_ARCHIVE; do
    [[ -n "${!_var:-}" ]] || { echo "[ERROR] 配置缺失: $_var" >&2; exit 1; }
done

# ── 配置变量绑定 ──────────────────────────────────────────────────────
PYTHON_BIN="$CFG_TOOLS_PYTHON_BIN"
BGZIP="$CFG_TOOLS_BGZIP"
TABIX="$CFG_TOOLS_TABIX"
BCFTOOLS="$CFG_TOOLS_BCFTOOLS"
PARALLEL="$CFG_TOOLS_PARALLEL"
RUN_FILTER=$(_resolve "$CFG_TOOLS_RUN_FILTER")
CXX_BIN="${CFG_TOOLS_CXX_BIN:-g++}"

GVCF_LIST="$CFG_INPUT_GVCF_LIST"
SCRIPT_GVCF_TO_VCF=$(_resolve "$CFG_SCRIPTS_GVCF_TO_VCF")
REF_FASTA=$(_resolve "$CFG_PATHS_REFERENCE_FASTA")
LOG_DIR=$(_resolve "$CFG_PATHS_LOG_DIR")

OUTDIR=$(_resolve "$CFG_OUTPUT_BASE")
VCF_OUTPUT_DIR="$OUTDIR/$CFG_OUTPUT_VCF"
ARCHIVE_DIR="$OUTDIR/$CFG_OUTPUT_ARCHIVE"

JOBS_CONVERT="${CFG_RUNTIME_JOBS_CONVERT:-4}"
BATCH_SIZE="${CFG_RUNTIME_BATCH_SIZE:-500}"
THREADS_BCFTOOLS="${CFG_RUNTIME_THREADS_BCFTOOLS:-1}"
PARALLEL_MERGE="${CFG_RUNTIME_PARALLEL_MERGE:-4}"
THREADS_FILTER="${CFG_RUNTIME_THREADS_FILTER:-64}"
DPR_THRESHOLD="${CFG_RUNTIME_DPR_THRESHOLD:-0.15}"
KEEP_INTERMEDIATE_VCF="${CFG_RUNTIME_KEEP_INTERMEDIATE_VCF:-true}"
# Step 5：写入最终 VCF 头部的 absent-sites 语义声明，以及是否丢弃全缺失位点
ABSENT_SITES="${CFG_RUNTIME_ABSENT_SITES:-ref}"
DROP_ALL_MISSING="${CFG_RUNTIME_DROP_ALL_MISSING:-false}"
# Step 3：bcftools merge 的 -m 模式，以及是否用 --missing-to-ref 把缺行补成 0/0。
# 本流程单样本 VCF 跳过有覆盖的参考位点，必须保留 --missing-to-ref；
# 但 -m both 会把同一 POS 的 N 与 indel 拆成两行并错补 0/0，故默认 -m all。
MERGE_MODE="${CFG_RUNTIME_MERGE_MODE:-all}"
MISSING_TO_REF="${CFG_RUNTIME_MISSING_TO_REF:-true}"
GLOBAL_MIN_NON_N_POS=""

STEP1_ENABLED="${CFG_STEPS_STEP1:-true}"
STEP3_ENABLED="${CFG_STEPS_STEP3:-true}"
STEP5_ENABLED="${CFG_STEPS_STEP5:-true}"

# ── 日志辅助函数 ──────────────────────────────────────────────────────
log_info()  { printf '[%s] [INFO]  %s\n' "$(date '+%Y-%m-%d %H:%M:%S')" "$*"; }
log_error() { printf '[%s] [ERROR] %s\n' "$(date '+%Y-%m-%d %H:%M:%S')" "$*" >&2; }

# ── 断点续跑辅助函数 ──────────────────────────────────────────────────

# 并行安全日志写入（flock 保护）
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
# step3/step5 的产物是全体样本的函数，而不是单个样本的函数。若只记录「跑过」，
# 追加样本后 step1 会处理新样本、step3 却整段跳过，最终 VCF 悄悄仍是旧的。
# 因此把决定输出内容的全部输入压成指纹存入日志第三列，指纹不同即重跑。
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

# ── 初始化目录 ────────────────────────────────────────────────────────
ensure_runtime_dirs() {
    local required_dirs=(
        "$VCF_OUTPUT_DIR"
        "$ARCHIVE_DIR"
        "$LOG_DIR/step0"
        "$LOG_DIR/step1"
        "$LOG_DIR/step3"
    )
    local dir
    for dir in "${required_dirs[@]}"; do
        mkdir -p "$dir" || { log_error "目录创建失败: $dir"; return 1; }
    done
    touch "$LOG_DIR/stage_success.log"
}

# ═══════════════════════════════════════════════════════════════════════
# Step 0: 统计全样本首个 REF 非 N 位点
# ═══════════════════════════════════════════════════════════════════════

_gvcf_first_non_n_position() {
    local gvcf="$1"
    local sample pos
    sample=$(_gvcf_sample_name "$gvcf")

    [[ -f "$gvcf" ]] || {
        printf '[ERROR] GVCF 文件不存在: %s\n' "$gvcf" >&2
        return 1
    }

    if [[ "$gvcf" == *.gz ]]; then
        pos=$(gzip -dc -- "$gvcf" \
            | awk 'BEGIN{FS="\t"} /^#/ {next} $4 != "N" {print $2; exit}')
    else
        pos=$(awk 'BEGIN{FS="\t"} /^#/ {next} $4 != "N" {print $2; exit}' "$gvcf")
    fi

    if [[ -z "$pos" ]]; then
        printf '[ERROR] 未找到 REF 非 N 位点: %s\n' "$gvcf" >&2
        return 1
    fi

    printf '%s\t%s\t%s\n' "$sample" "$pos" "$gvcf"
}

export -f _gvcf_first_non_n_position

step0_find_global_min_non_n() {
    log_info "=== Step 0: 统计全样本首个 REF 非 N 位点 ==="

    [[ -f "$GVCF_LIST" ]] || { log_error "GVCF 列表不存在: $GVCF_LIST"; return 1; }

    local gvcf_count
    gvcf_count=$(grep -c '[^[:space:]]' "$GVCF_LIST" 2>/dev/null || echo 0)
    log_info "共 $gvcf_count 个 GVCF 文件（来自 $GVCF_LIST）"
    [[ "$gvcf_count" -gt 0 ]] || { log_error "GVCF 列表为空"; return 1; }

    local tmp_positions final_positions
    final_positions="$LOG_DIR/step0/first_non_n_positions.tsv"

    # 本步要把每个 GVCF 从头扫到首个 REF 非 N 位点，代价随样本数线性增长，
    # 原实现没有断点续跑、每轮全量重扫。指纹取输入清单内容：清单不变直接复用。
    local fingerprint
    fingerprint=$(_stage_fingerprint "$(sha1sum "$GVCF_LIST" | cut -c1-40)")
    if _is_stage_done "step0" "$fingerprint" && [[ -f "$final_positions" ]]; then
        GLOBAL_MIN_NON_N_POS=$(awk 'BEGIN{FS="\t"} NR>1 && (min=="" || $2 < min){min=$2} END{print min}' "$final_positions")
        if [[ -n "$GLOBAL_MIN_NON_N_POS" ]]; then
            log_info "[SKIP] Step 0 已完成（GVCF 清单未变），全局最小 REF 非 N 位点: $GLOBAL_MIN_NON_N_POS"
            return 0
        fi
        log_info "[WARN] Step 0 统计表不可用，重新计算"
    fi

    tmp_positions=$(mktemp "$LOG_DIR/step0/first_non_n_positions.XXXXXX.tsv")

    if ! grep '[^[:space:]]' "$GVCF_LIST" \
        | "$PARALLEL" --bar -j "$JOBS_CONVERT" _gvcf_first_non_n_position {} \
        > "$tmp_positions"; then
        rm -f "$tmp_positions"
        log_error "Step 0: 首个 REF 非 N 位点统计失败"
        return 1
    fi

    local found_count
    found_count=$(wc -l < "$tmp_positions")
    if (( found_count != gvcf_count )); then
        rm -f "$tmp_positions"
        log_error "Step 0: 统计结果数量不一致（预期 $gvcf_count，实际 $found_count）"
        return 1
    fi

    GLOBAL_MIN_NON_N_POS=$(awk 'BEGIN{FS="\t"} NR==1{min=$2} $2 < min{min=$2} END{print min}' "$tmp_positions")
    if [[ -z "$GLOBAL_MIN_NON_N_POS" ]]; then
        rm -f "$tmp_positions"
        log_error "Step 0: 无法计算全局最小 REF 非 N 位点"
        return 1
    fi

    {
        printf 'sample\tfirst_non_n_pos\tgvcf_path\n'
        sort -k2,2n "$tmp_positions"
    } > "$final_positions"
    rm -f "$tmp_positions"

    log_info "全局最小 REF 非 N 位点: $GLOBAL_MIN_NON_N_POS"
    log_info "统计表: $final_positions"
    _mark_stage_done "step0" "$fingerprint"
}

# ═══════════════════════════════════════════════════════════════════════
# Step 1: GVCF → 每样本精简 VCF（并行，断点续跑）
# ═══════════════════════════════════════════════════════════════════════

# 从 GVCF 头部 #CHROM 行第 10 列提取样本名，与 Python 脚本行为完全一致。
# 部分 GVCF 文件名与头部样本名不同（如 hc.000-0500-1982 实际样本为 111-1891-3557），
# 必须从头部读取才能与 Python 生成的 VCF 文件名对应。
_gvcf_sample_name() {
    local gvcf="$1"
    local name
    name=$(zcat "$gvcf" 2>/dev/null | awk '/^#CHROM/{print $10; exit}')
    if [[ -z "$name" ]]; then
        # 回退：从文件名推断
        name=$(basename "$gvcf")
        name="${name%.nochr.gvcf.gz}"; name="${name%.gvcf.gz}"
        name="${name%.g.vcf.gz}";      name="${name%.vcf.gz}"
        [[ "$name" == hc.* ]] && name="${name#hc.}"
    fi
    printf '%s\n' "$name"
}

_gvcf2vcf_one_sample() {
    local gvcf="$1"
    local sample
    sample=$(_gvcf_sample_name "$gvcf")

    # 已完成样本由主脚本预先过滤（见 step1_gvcf2vcf），此处不再逐样本扫日志
    [[ -f "$gvcf" ]] || {
        log_error "GVCF 文件不存在: $gvcf"
        _log_sample step1 fail "$sample"
        return 1
    }

    log_info "[START] step1 $sample"

    "$PYTHON_BIN" "$SCRIPT_GVCF_TO_VCF" \
        --gvcf       "$gvcf" \
        --output-dir "$VCF_OUTPUT_DIR" \
        --ref-fasta  "$REF_FASTA" \
        --min-pos    "$GLOBAL_MIN_NON_N_POS" \
        --bgzip      "$BGZIP" \
        --tabix      "$TABIX" \
        --dpr-threshold "$DPR_THRESHOLD" || {
        _log_sample step1 fail "$sample"
        log_error "GVCF → VCF 失败: $sample"
        return 1
    }

    _log_sample step1 success "$sample"
    log_info "[DONE] step1 $sample"
}

export -f _gvcf2vcf_one_sample _gvcf_sample_name _is_done _log_sample log_info log_error
export PYTHON_BIN SCRIPT_GVCF_TO_VCF VCF_OUTPUT_DIR REF_FASTA BGZIP TABIX LOG_DIR GLOBAL_MIN_NON_N_POS DPR_THRESHOLD

step1_gvcf2vcf() {
    log_info "=== Step 1: GVCF → 每样本精简 VCF ==="

    [[ -f "$GVCF_LIST" ]] || { log_error "GVCF 列表不存在: $GVCF_LIST"; return 1; }

    local gvcf_count
    gvcf_count=$(grep -c '[^[:space:]]' "$GVCF_LIST" 2>/dev/null || echo 0)
    log_info "共 $gvcf_count 个 GVCF 文件（来自 $GVCF_LIST）"
    [[ "$gvcf_count" -gt 0 ]] || { log_error "GVCF 列表为空"; return 1; }

    # 一次性载入完成集合。样本名需从 GVCF 头部读取，但 step0 的统计表里已经有
    # sample→gvcf 的对应关系，直接复用即可，无需为了判断完成状态再 zcat 一遍。
    local -A completed=()
    if [[ -f "$LOG_DIR/step1/success.log" ]]; then
        while IFS=$'\t' read -r done_sample _; do
            [[ -n "$done_sample" ]] && completed["$done_sample"]=1
        done < "$LOG_DIR/step1/success.log"
    fi

    local -A gvcf_to_sample=()
    local positions_table="$LOG_DIR/step0/first_non_n_positions.tsv"
    if [[ -f "$positions_table" ]]; then
        while IFS=$'\t' read -r map_sample _ map_gvcf; do
            [[ -n "${map_gvcf:-}" ]] && gvcf_to_sample["$map_gvcf"]="$map_sample"
        done < <(tail -n +2 "$positions_table")
    fi

    local pending_list="$LOG_DIR/step1/pending.txt"
    : > "$pending_list"
    local skipped=0
    while IFS= read -r gvcf_path; do
        [[ -n "${gvcf_path// /}" ]] || continue
        local sample="${gvcf_to_sample[$gvcf_path]:-}"
        # 映射表里没有的（清单新增但 step0 未覆盖）保守地交给 worker 处理
        if [[ -n "$sample" && -n "${completed[$sample]:-}" ]]; then
            skipped=$((skipped + 1))
            continue
        fi
        printf '%s\n' "$gvcf_path" >> "$pending_list"
    done < <(grep '[^[:space:]]' "$GVCF_LIST")

    local pending_count
    pending_count=$(wc -l < "$pending_list")
    log_info "Step 1: 已完成 $skipped 个，本次待处理 $pending_count 个"

    # 记录 fail.log 当前行数作为水位线：只统计本轮新产生的失败。
    # fail.log 是历史累积的，若某个失败样本后来被移出输入清单，
    # 旧实现会把它一直算作失败、永久阻塞流程。
    local fail_watermark=0
    [[ -f "$LOG_DIR/step1/fail.log" ]] && fail_watermark=$(wc -l < "$LOG_DIR/step1/fail.log")

    if (( pending_count > 0 )); then
        # 加 || true：GNU parallel 在有任务失败时返回非零，而 set -e + pipefail
        # 会让脚本当场退出，下面的失败汇总就成了永远执行不到的死代码。
        "$PARALLEL" --bar -j "$JOBS_CONVERT" _gvcf2vcf_one_sample {} < "$pending_list" || true
    fi

    local fail_count=0
    if [[ -f "$LOG_DIR/step1/fail.log" ]]; then
        while IFS=$'\t' read -r done_sample _; do
            [[ -n "$done_sample" ]] && completed["$done_sample"]=1
        done < "$LOG_DIR/step1/success.log"
        while IFS= read -r sample; do
            [[ -n "$sample" ]] || continue
            [[ -n "${completed[$sample]:-}" ]] || (( fail_count++ )) || true
        done < <(tail -n +$((fail_watermark + 1)) "$LOG_DIR/step1/fail.log" | sort -u)
    fi
    if (( fail_count > 0 )); then
        log_error "Step 1: $fail_count 个样本失败 — 详见 $LOG_DIR/step1/fail.log"
        return 1
    fi
}

# ═══════════════════════════════════════════════════════════════════════
# Step 3: 两阶段批量 VCF 合并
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
    # 而沿用内容过期的 partial。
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
    log_info "合并批次 $batch_num ..."

    local attempt=0 merge_ok=0
    while (( attempt < 50 )); do
        (( attempt++ )) || true

        local vcf_count
        vcf_count=$(wc -l < "$work_batch" 2>/dev/null || echo 0)
        if (( vcf_count == 0 )); then
            log_info "[WARN] 批次 $batch_num：所有 VCF 无效，跳过"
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

        # 从 stderr 解析无法打开的 VCF 路径。
        # bcftools 错误格式为：Failed to open file "/path": ...
        # 必须只提取裸路径，不能带 file " 前缀，否则 grep -vF 无法匹配 work_batch 中的行。
        local bad_vcfs
        bad_vcfs=$(grep -oP '(?<=Failed to open file ")[^"]+' "$stderr_tmp" 2>/dev/null \
            | sed 's/[[:space:]]*$//' || true)
        # 兼容不带引号的旧版 bcftools 格式：Failed to open /path:
        if [[ -z "$bad_vcfs" ]]; then
            bad_vcfs=$(grep -oP '(?<=Failed to open )[^: ]+' "$stderr_tmp" 2>/dev/null \
                | sed 's/[[:space:]]*$//' || true)
        fi
        rm -f "$stderr_tmp"

        if [[ -z "$bad_vcfs" ]]; then
            rm -f "$work_batch"
            _log_sample step3 fail "$batch_id"
            log_error "bcftools merge 失败: 批次 $batch_num（无法识别问题文件）"
            return 1
        fi

        while IFS= read -r bad_vcf; do
            [[ -z "$bad_vcf" ]] && continue
            log_info "[WARN] 批次 $batch_num 第 $attempt 次：剔除问题文件: $bad_vcf"
            (
                flock -x 200
                printf '%s\t%s\t%s\n' "$(date -Iseconds)" "batch_${batch_num}" "$bad_vcf" \
                    >> "$invalid_log"
            ) 200>"$LOG_DIR/step3/.invalid_vcf.lock"
            grep -vF "$bad_vcf" "$work_batch" > "${work_batch}.tmp" \
                && mv "${work_batch}.tmp" "$work_batch" || true
        done <<< "$bad_vcfs"
    done

    rm -f "$work_batch"

    if (( merge_ok == 0 )); then
        _log_sample step3 fail "$batch_id"
        log_error "bcftools merge 失败: 批次 $batch_num（超出最大重试次数）"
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
    log_info "=== Step 3: 批量 VCF 合并 ==="

    local batch_dir="$ARCHIVE_DIR/batch_files"
    local vcf_list_file="$ARCHIVE_DIR/vcf_list.txt"
    mkdir -p "$batch_dir"

    # 从 step1 success.log 构建 VCF 路径列表
    local step1_log="$LOG_DIR/step1/success.log"
    [[ -f "$step1_log" ]] || {
        log_error "Step 1 success.log 不存在: $step1_log"
        return 1
    }

    awk -F'\t' '{print $1}' "$step1_log" \
        | sort -u \
        | awk -v dir="$VCF_OUTPUT_DIR" '{print dir "/" $1 ".vcf.gz"}' \
        > "$vcf_list_file"

    local total
    total=$(wc -l < "$vcf_list_file")
    log_info "共 $total 个样本（来自 step1 日志）"
    [[ "$total" -gt 0 ]] || { log_error "step1 success.log 中无样本"; return 1; }

    # 阶段指纹 = 参与合并的样本集合 + 批次大小 + 合并策略；任一变化都会自动触发重跑
    local fingerprint
    fingerprint=$(_stage_fingerprint "$(sha1sum "$vcf_list_file" | cut -c1-40)" "$BATCH_SIZE" \
                                     "$MERGE_MODE" "$MISSING_TO_REF")
    if _is_stage_done "step3" "$fingerprint"; then
        log_info "[SKIP] Step 3 已完成（样本集合与批次大小均未变化）"
        rm -rf "$batch_dir"
        return 0
    fi

    # 按批次分组：批次文件以内容哈希命名，同时登记对应 partial 路径，
    # 最终合并直接用这份清单，不再 ls 扫盘（避免捞进上一轮残留的 partial）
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

    log_info "共划分 $batch_counter 个批次"

    # 并行处理各批次；失败不当场中断，跑完统一汇总
    "$PARALLEL" -j "$PARALLEL_MERGE" _merge_one_batch ::: "$batch_dir"/batch_*.txt || true
    rm -rf "$batch_dir"

    # 检查批次失败
    local batch_fail_count=0
    if [[ -f "$LOG_DIR/step3/fail.log" ]]; then
        while IFS= read -r batch_id; do
            [[ -n "$batch_id" ]] || continue
            _is_done "step3" "$batch_id" || (( batch_fail_count++ )) || true
        done < "$LOG_DIR/step3/fail.log"
    fi
    if (( batch_fail_count > 0 )); then
        log_error "Step 3: $batch_fail_count 个批次失败 — 详见 $LOG_DIR/step3/fail.log"
        return 1
    fi

    # 合并所有 partial → merged.vcf.gz
    # 清单来自上面登记的本轮批次，不用 ls 扫盘；仅剔除「整批 VCF 全部无效」
    # 而未产出文件的批次。
    log_info "合并所有 partial VCF ..."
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
            --threads   "$THREADS_BCFTOOLS" \
            --file-list "$partial_list" \
            -Oz -o "$ARCHIVE_DIR/merged.vcf.gz"
        "$BCFTOOLS" index --threads "$THREADS_BCFTOOLS" "$ARCHIVE_DIR/merged.vcf.gz"
        if [[ "$KEEP_INTERMEDIATE_VCF" != "true" ]]; then
            while IFS= read -r partial_path; do
                [[ -n "$partial_path" ]] || continue
                rm -f "$partial_path" "${partial_path}.csi"
            done < "$partial_list"
        fi
    fi
    # 保留 partial_list.txt 便于排查本轮实际合并了哪些批次

    log_info "合并完成: $ARCHIVE_DIR/merged.vcf.gz"
    _mark_stage_done "step3" "$fingerprint"
}

# ═══════════════════════════════════════════════════════════════════════
# Step 5: N 值过滤（C++ 多线程）
# ═══════════════════════════════════════════════════════════════════════
step5_filter_n() {
    log_info "=== Step 5: N 值过滤 (C++) ==="

    local input_vcf="$ARCHIVE_DIR/merged.vcf.gz"
    local output_vcf="$ARCHIVE_DIR/merged_clean.vcf.gz"

    [[ -f "$input_vcf" ]] || {
        log_error "Step 5 输入不存在: $input_vcf"
        return 1
    }
    [[ -f "$RUN_FILTER" ]] || {
        log_error "run_filter.sh 不存在: $RUN_FILTER"
        return 1
    }

    # 指纹取输入 VCF 的规模与时间戳，外加影响输出内容的过滤参数与过滤器源码：
    # step3 重新产出 merged.vcf.gz、或过滤逻辑/参数变化后，本步都会重跑
    local fingerprint
    fingerprint=$(_stage_fingerprint "$(_file_stamp "$input_vcf")" \
                                     "$(_file_stamp "$(dirname "$RUN_FILTER")/5-1-filter_n_alts.cpp")" \
                                     "$ABSENT_SITES" "$DROP_ALL_MISSING")
    if _is_stage_done "step5" "$fingerprint"; then
        log_info "[SKIP] Step 5 已完成（输入未变化）"
        return 0
    fi

    log_info "输入  : $input_vcf"
    log_info "输出  : $output_vcf"
    log_info "线程数: $THREADS_FILTER"
    log_info "absent-sites 声明: $ABSENT_SITES / 丢弃全缺失位点: $DROP_ALL_MISSING"

    # 将工具目录置于 PATH 最前，确保 run_filter 调用正确版本的 bgzip/tabix/bcftools
    local tool_dir
    tool_dir="$(dirname "$BGZIP")"
    PATH="$tool_dir:$PATH" CXX_BIN="$CXX_BIN" bash "$RUN_FILTER" \
        "$input_vcf" "$output_vcf" "$THREADS_FILTER" \
        "$ABSENT_SITES" "$DROP_ALL_MISSING" || {
        log_error "N 值过滤失败"
        return 1
    }

    log_info "N 值过滤完成: $output_vcf"
    _mark_stage_done "step5" "$fingerprint"
}

# ═══════════════════════════════════════════════════════════════════════
# 主入口
# ═══════════════════════════════════════════════════════════════════════
main() {
    log_info "GVCF → VCF pipeline 启动"
    log_info "配置文件   : $CONFIG_PATH"
    log_info "GVCF 列表  : $GVCF_LIST"
    log_info "参考 FASTA : $REF_FASTA"
    log_info "输出目录   : $OUTDIR"

    ensure_runtime_dirs

    if [[ "$STEP1_ENABLED" == "true" ]]; then
        step0_find_global_min_non_n
        export GLOBAL_MIN_NON_N_POS
        step1_gvcf2vcf
    else
        log_info "[SKIP] Step 1 已在配置中禁用"
    fi

    if [[ "$STEP3_ENABLED" == "true" ]]; then
        step3_merge
    else
        log_info "[SKIP] Step 3 已在配置中禁用"
    fi

    if [[ "$STEP5_ENABLED" == "true" ]]; then
        step5_filter_n
    else
        log_info "[SKIP] Step 5 已在配置中禁用"
    fi

    log_info "Pipeline 完成。最终输出: $ARCHIVE_DIR/merged_clean.vcf.gz"
}

main "$@"
