#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
PROJECT_ROOT=$(cd "$SCRIPT_DIR/.." && pwd)
CONFIG_PATH="$PROJECT_ROOT/conf/Config.yaml"

if [[ ! -f "$CONFIG_PATH" ]]; then
    echo "[ERROR] Config file not found: $CONFIG_PATH" >&2
    exit 1
fi

source "$PROJECT_ROOT/script/load_config.sh" "$CONFIG_PATH"
bash "$PROJECT_ROOT/script/check_env.sh" "$CONFIG_PATH" >/dev/null

usage() {
    cat <<EOF
Usage:
  bash pipe/run_rename_fasta.sh [rename_table.tsv]

Description:
  Read a TSV file with two columns:
    column 1: absolute path to input FASTA
    column 2: absolute path to output FASTA

  For each FASTA, rename contigs to:
    <input_filename_without_extension>-1
    <input_filename_without_extension>-2
    ...

Examples:
  bash pipe/run_rename_fasta.sh
  bash pipe/run_rename_fasta.sh input/fasta_rename.tsv
EOF
}

require_var() {
    local var_name="$1"
    if [[ -z "${!var_name:-}" ]]; then
        echo "[ERROR] Missing required config value: $var_name" >&2
        exit 1
    fi
}

resolve_project_path() {
    local raw_path="$1"
    if [[ "$raw_path" = /* ]]; then
        printf '%s\n' "$raw_path"
    else
        printf '%s\n' "$PROJECT_ROOT/$raw_path"
    fi
}

require_var CFG_PROJECT_INPUT_TSV
require_var CFG_TOOLS_AWK_BIN
require_var CFG_TOOLS_XARGS_BIN
require_var CFG_RUNTIME_JOBS
require_var CFG_RUNTIME_OVERWRITE

default_input_tsv=$(resolve_project_path "$CFG_PROJECT_INPUT_TSV")
awk_bin="$CFG_TOOLS_AWK_BIN"
xargs_bin="$CFG_TOOLS_XARGS_BIN"
parallel_bin="${CFG_TOOLS_PARALLEL_BIN:-parallel}"
jobs="$CFG_RUNTIME_JOBS"
overwrite_flag="${CFG_RUNTIME_OVERWRITE,,}"
rename_script="$PROJECT_ROOT/script/rename_fasta_contigs.sh"
worker_script="$PROJECT_ROOT/script/process_fasta_job.sh"

export FASTA_RENAME_AWK_BIN="$awk_bin"
export FASTA_RENAME_OVERWRITE="$overwrite_flag"
export FASTA_RENAME_SCRIPT="$rename_script"

if [[ "${1:-}" == "-h" || "${1:-}" == "--help" ]]; then
    usage
    exit 0
fi

input_tsv="${1:-$default_input_tsv}"
if [[ "$input_tsv" != /* ]]; then
    input_tsv="$(pwd)/$input_tsv"
fi

if [[ ! -f "$input_tsv" ]]; then
    echo "[ERROR] Input TSV not found: $input_tsv" >&2
    exit 1
fi

if [[ ! "$jobs" =~ ^[1-9][0-9]*$ ]]; then
    echo "[ERROR] runtime.jobs must be a positive integer: $jobs" >&2
    exit 1
fi

job_stream=$(mktemp)
trap 'rm -f "$job_stream"' EXIT

line_number=0
job_count=0

while IFS=$'\t' read -r input_fasta output_fasta extra_columns || [[ -n "${input_fasta:-}" || -n "${output_fasta:-}" || -n "${extra_columns:-}" ]]; do
    line_number=$((line_number + 1))

    if [[ -z "${input_fasta:-}" && -z "${output_fasta:-}" && -z "${extra_columns:-}" ]]; then
        continue
    fi

    if [[ "${input_fasta:0:1}" == "#" ]]; then
        continue
    fi

    if [[ -n "${extra_columns:-}" ]]; then
        echo "[ERROR] TSV line $line_number has more than 2 columns: $input_tsv" >&2
        exit 1
    fi

    if [[ -z "${input_fasta:-}" || -z "${output_fasta:-}" ]]; then
        echo "[ERROR] TSV line $line_number must have exactly 2 tab-separated columns." >&2
        exit 1
    fi

    if [[ "$input_fasta" != /* || "$output_fasta" != /* ]]; then
        echo "[ERROR] TSV line $line_number must use absolute paths in both columns." >&2
        exit 1
    fi

    if [[ ! -f "$input_fasta" ]]; then
        echo "[ERROR] Input FASTA not found at line $line_number: $input_fasta" >&2
        exit 1
    fi

    printf '%s\0%s\0' "$input_fasta" "$output_fasta" >> "$job_stream"
    job_count=$((job_count + 1))
done < "$input_tsv"

if [[ "$job_count" -eq 0 ]]; then
    echo "[ERROR] No valid jobs found in TSV: $input_tsv" >&2
    exit 1
fi

if command -v "$parallel_bin" >/dev/null 2>&1; then
    echo "[INFO] Running $job_count job(s) with GNU parallel ($jobs concurrent tasks)."
    "$parallel_bin" --will-cite -0 -N 2 -j "$jobs" \
        bash "$worker_script" {1} {2} \
        :::: "$job_stream"
else
    echo "[INFO] GNU parallel not found. Falling back to xargs ($jobs concurrent tasks)."
    "$xargs_bin" -0 -n 2 -P "$jobs" \
        bash "$worker_script" \
        < "$job_stream"
fi

echo "[OK] Processed $job_count FASTA file(s) from: $input_tsv"
