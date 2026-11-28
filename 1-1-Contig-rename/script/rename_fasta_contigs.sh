#!/usr/bin/env bash
set -euo pipefail

usage() {
    cat <<'EOF'
Usage:
  bash script/rename_fasta_contigs.sh --input INPUT.fa --output OUTPUT.fa --prefix PREFIX --awk-bin awk

Required arguments:
  --input      Input FASTA file
  --output     Output FASTA file
  --prefix     New contig prefix, usually derived from input filename

Optional arguments:
  --awk-bin    awk executable to use (default: awk)
EOF
}

INPUT_FASTA=""
OUTPUT_FASTA=""
PREFIX=""
AWK_BIN="awk"

while [[ $# -gt 0 ]]; do
    case "$1" in
        --input)
            INPUT_FASTA="${2:-}"
            shift 2
            ;;
        --output)
            OUTPUT_FASTA="${2:-}"
            shift 2
            ;;
        --prefix)
            PREFIX="${2:-}"
            shift 2
            ;;
        --awk-bin)
            AWK_BIN="${2:-}"
            shift 2
            ;;
        -h|--help)
            usage
            exit 0
            ;;
        *)
            echo "[ERROR] Unknown argument: $1" >&2
            usage >&2
            exit 1
            ;;
    esac
done

if [[ -z "$INPUT_FASTA" || -z "$OUTPUT_FASTA" || -z "$PREFIX" ]]; then
    echo "[ERROR] --input, --output, and --prefix are required." >&2
    usage >&2
    exit 1
fi

if [[ ! -f "$INPUT_FASTA" ]]; then
    echo "[ERROR] Input FASTA not found: $INPUT_FASTA" >&2
    exit 1
fi

output_dir=$(dirname "$OUTPUT_FASTA")
mkdir -p "$output_dir"

"$AWK_BIN" -v prefix="$PREFIX" '
BEGIN {
    contig_index = 0
}

/^>/ {
    contig_index++
    header_body = substr($0, 2)
    split(header_body, header_parts, /[[:space:]]+/)
    original_id = header_parts[1]
    description = substr(header_body, length(original_id) + 1)
    printf ">%s-%d%s\n", prefix, contig_index, description
    next
}

{
    print
}
' "$INPUT_FASTA" > "$OUTPUT_FASTA"

echo "[OK] Renamed $INPUT_FASTA -> $OUTPUT_FASTA"
