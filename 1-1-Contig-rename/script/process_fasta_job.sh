#!/usr/bin/env bash
set -euo pipefail

usage() {
    cat <<'EOF'
Usage:
  bash script/process_fasta_job.sh \
    INPUT.fa \
    OUTPUT.fa

Required environment variables:
  FASTA_RENAME_AWK_BIN
  FASTA_RENAME_OVERWRITE
  FASTA_RENAME_SCRIPT
EOF
}

if [[ "${1:-}" == "-h" || "${1:-}" == "--help" ]]; then
    usage
    exit 0
fi

INPUT_FASTA="${1:-}"
OUTPUT_FASTA="${2:-}"
AWK_BIN="${FASTA_RENAME_AWK_BIN:-}"
OVERWRITE="${FASTA_RENAME_OVERWRITE:-false}"
RENAME_SCRIPT="${FASTA_RENAME_SCRIPT:-}"

if [[ -z "$INPUT_FASTA" || -z "$OUTPUT_FASTA" || -z "$RENAME_SCRIPT" || -z "$AWK_BIN" ]]; then
    echo "[ERROR] Missing positional arguments or required environment variables." >&2
    usage >&2
    exit 1
fi

if [[ ! -f "$INPUT_FASTA" ]]; then
    echo "[ERROR] Input FASTA not found: $INPUT_FASTA" >&2
    exit 1
fi

if [[ ! -f "$RENAME_SCRIPT" ]]; then
    echo "[ERROR] Rename script not found: $RENAME_SCRIPT" >&2
    exit 1
fi

overwrite_flag="${OVERWRITE,,}"
if [[ -f "$OUTPUT_FASTA" && "$overwrite_flag" != "true" ]]; then
    echo "[ERROR] Output FASTA already exists: $OUTPUT_FASTA" >&2
    exit 1
fi

prefix=$(basename "$INPUT_FASTA")
prefix="${prefix%.*}"
if [[ -z "$prefix" ]]; then
    echo "[ERROR] Failed to derive prefix from input FASTA: $INPUT_FASTA" >&2
    exit 1
fi

mkdir -p "$(dirname "$OUTPUT_FASTA")"

bash "$RENAME_SCRIPT" \
    --input "$INPUT_FASTA" \
    --output "$OUTPUT_FASTA" \
    --prefix "$prefix" \
    --awk-bin "$AWK_BIN"
