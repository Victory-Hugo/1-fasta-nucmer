#!/usr/bin/env bash
set -euo pipefail
#* 结合了minimap2的超快单倍型组装FASTA转VCF脚本
#* 使用方式：
#* bash \
#*  pipe/1-pipeline-fasta2vcf.sh \
#*  conf/1-pipeline-fasta2vcf.yaml 

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
if [[ $# -gt 0 && "$1" != -* ]]; then CONF="$1"; shift; else CONF="$ROOT/conf/1-pipeline-fasta2vcf.yaml"; fi
[[ -f "$CONF" ]] || { echo "config not found: $CONF" >&2; exit 1; }
# 读取配置 project 段的键值（去掉引号与行尾注释）
conf_get() {
    awk -v key="$1" '
        /^[^[:space:]#]/ { sec = $0; sub(/:.*/, "", sec) }
        sec == "project" && $0 ~ "^[[:space:]]+" key ":" {
            v = $0; sub(/^[^:]*:[[:space:]]*/, "", v); sub(/[[:space:]]+#.*$/, "", v)
            gsub(/^["\x27]|["\x27]$/, "", v); print v; exit
        }' "$CONF"
}
BASE="$(conf_get base_dir)"
CONF_DIR="$(cd "$(dirname "$CONF")" && pwd)"
if [[ -z "$BASE" ]]; then BASE="$(dirname "$CONF_DIR")"; elif [[ "$BASE" != /* ]]; then BASE="$CONF_DIR/$BASE"; fi
BIN="$(conf_get bin)"
BIN="${BIN:-bin/fasta2vcf}"
[[ "$BIN" == /* ]] || BIN="$BASE/$BIN"
# 自定义名称（top / ps 中显示的进程名）：不存在时建立指向编译产物的链接
BUILT="$ROOT/bin/fasta2vcf"
if [[ ! -e "$BIN" && -x "$BUILT" ]]; then
    mkdir -p "$(dirname "$BIN")"
    if [[ "$(cd "$(dirname "$BIN")" && pwd)" == "$ROOT/bin" ]]; then ln -s "fasta2vcf" "$BIN"; else ln -s "$BUILT" "$BIN"; fi
fi
[[ -x "$BIN" ]] || { echo "executable not found: $BIN (run: bash fasta2vcf/build.sh)" >&2; exit 1; }
LOG_DIR="$ROOT/logs"; mkdir -p "$LOG_DIR"
LOG="$LOG_DIR/fasta2vcf.$(date +%Y%m%d_%H%M%S).log"
echo "log: $LOG" >&2
set +e
"$BIN" --config "$CONF" "$@" 2> >(tee "$LOG" >&2)
rc=$?
set -e
wait
exit $rc
